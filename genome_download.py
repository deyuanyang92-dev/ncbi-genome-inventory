#!/usr/bin/env python3
"""Download NCBI genome assemblies with filters, verified files and incremental updates.

Inputs (one of):
  -t/--taxon NAME|TAXID     every assembly of a taxon and its descendants (NCBI Datasets v2)
  -i/--inputfile FILE       accession list, one per line (ncbi_datasets_v9.3.py input)  | --accessions A,B
  --inventory TSV           <taxon>_assemblies.tsv written by genome_inventory.py (enables --require-data,
                            --same-sample-mito, --where and --mito)
Filters (all optional, combined with AND; docs/DOWNLOAD_DESIGN.md gives the exact semantics):
  --source, --versions, --assembly-level, --refseq-category, --exclude-atypical/-mag/-contaminated/-alternate/
  -mito-only/-ani-failed, --released-after/-before, --min-size/--max-size, --max-contigs, --min-contig-n50,
  --min-scaffold-n50, --min-busco, --min-checkm-completeness, --max-checkm-contamination, --if-missing,
  --annotated, --species/--exclude-species, --taxids/--exclude-taxids, --exclude-accessions,
  --best-per-species, --max-per-species, --max-per-genus, --require-data, --same-sample-mito, --where
Formats: --include genome,gff3,gtf,gbff,rna,cds,protein,seq-report,summary  [--gzip] [--layout] [--rename]
Every run writes <out>/selection.tsv, filter_reasons.tsv, assemblies_selected.tsv, update_report.tsv,
manifest.json/.tsv and run_summary.json; --dry-run stops before downloading.

Downloads go DIRECT: proxy variables are ignored by this script and removed from the environment of the
datasets CLI; --ncbi-proxy env (= --allow-proxy) is the only way to proxy downloads
(--ncbi-proxy auto: only metadata queries fall back to the proxy, with a WARNING). Exit codes: 0 ok, 1 some assemblies failed or
were not found, 2 usage error, 3 metadata (NCBI query) error, 4 direct-connection policy error.

Examples:
  python3 genome_download.py Siboglinidae --preset chromosome -n      # new style; -h = short help, --help-all = all
  python3 genome_download.py -t Siboglinidae -o sib --best-per-species --assembly-level chromosome,complete --dry-run
  python3 genome_download.py -i accessions.txt -o genomes --include genome,gff3,protein --gzip
  python3 genome_download.py --inventory Annelida_assemblies.tsv --require-data HiFi,Hi-C --mito fasta -o hifi
  python3 genome_download.py -i acc.txt -o out --mode all --include genome,gbff,gff3       # old v9.3 usage
Standard library only (Python >= 3.8). Optional: NCBI_API_KEY / NCBI_EMAIL.
"""
import argparse
import csv
import datetime
import gzip
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import urllib.parse
import urllib.request
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import core
import dlcore
import ncbi
from dlcore import UsageError
from ncbi import DATASETS, Client, NcbiError, resolve_taxid

__version__ = "1.0"
PROXY_VARS = ("http_proxy", "https_proxy", "ftp_proxy", "all_proxy", "HTTP_PROXY", "HTTPS_PROXY", "FTP_PROXY",
              "ALL_PROXY", "socks_proxy", "SOCKS_PROXY")
EXIT_OK, EXIT_FAILED, EXIT_USAGE, EXIT_METADATA, EXIT_DIRECT = 0, 1, 2, 3, 4
CHUNK = 1 << 20
LOCK = threading.Lock()


def log(msg):
    print(f"[{datetime.datetime.now():%H:%M:%S}] {msg}", flush=True)


def now():
    return datetime.datetime.now().astimezone().isoformat(timespec="seconds")


# ---------------------------------------------------------------- direct connection
def child_env(allow_proxy):
    env = dict(os.environ)
    if not allow_proxy:
        for k in PROXY_VARS:
            env.pop(k, None)
        env["NO_PROXY"] = env["no_proxy"] = "*"
    return env


def make_opener(allow_proxy):
    return urllib.request.build_opener() if allow_proxy else urllib.request.build_opener(urllib.request.ProxyHandler({}))


def make_transport(opener, api_key):
    def transport(url, data=None):
        h = {"Accept": "application/json, text/xml, */*", "User-Agent": f"ncbi_genome_download/{__version__}"}
        if api_key and "api.ncbi.nlm.nih.gov" in url:
            h["api-key"] = api_key
        with opener.open(urllib.request.Request(url, data=data, headers=h), timeout=300) as r:
            return r.read().decode("utf-8", errors="replace")
    return transport


# ---------------------------------------------------------------- metadata
def fetch_taxon_reports(cl, taxid, versions, server):
    p = {"filters.assembly_version": "current" if versions == "latest" else "all_assemblies"}
    p.update(server)
    return list(cl.datasets_pages(f"genome/taxon/{taxid}/dataset_report", p, page_size=500))


def fetch_accession_reports(cl, accs, all_versions=True):
    out = []
    for i in range(0, len(accs), 100):
        part = ",".join(urllib.parse.quote(a) for a in accs[i:i + 100])
        p = {"filters.assembly_version": "all_assemblies" if all_versions else "current"}
        out += list(cl.datasets_pages(f"genome/accession/{part}/dataset_report", p, page_size=100))
    return out


def fetch_taxonomy(cl, taxids, cache_file):
    cache = json.loads(cache_file.read_text(encoding="utf-8")) if cache_file.exists() else {}
    new = sorted({t for t in taxids if t and t not in cache})
    for i in range(0, len(new), 100):
        tax = core.parse_taxonomy_xml(cl.efetch_ids("taxonomy", new[i:i + 100]))
        for t, v in tax.items():
            cache[t] = {"species": v.get("species", ""), "genus": v.get("genus", ""), "family": v.get("family", ""),
                        "rank_derived": v.get("rank_derived", ""), "ancestors": v.get("ancestors", [])}
    if new:
        cache_file.parent.mkdir(parents=True, exist_ok=True)
        tmp = cache_file.with_suffix(".tmp")
        tmp.write_text(json.dumps(cache), encoding="utf-8")
        tmp.replace(cache_file)
    return cache


# ---------------------------------------------------------------- manifest
def migrate_manifest(m):
    """Schema 1 ({base: entry} + history list) -> schema 2 ({accession: entry} + current {base: accession}).
    The live entry wins over a history copy of the same accession."""
    new = {}
    for e in m.get("history", []):
        if e.get("accession"):
            new[e["accession"]] = dict(e, base=dlcore.split_acc(e["accession"])[1])
    for base, e in m.get("entries", {}).items():
        new[e.get("accession") or base] = dict(e, base=base)
    out = {k: v for k, v in m.items() if k not in ("entries", "history")}
    out.update(schema=2, entries=new, migrated_from_schema=m.get("schema", 1))
    return out


def load_manifest(path):
    """manifest.json, schema 2: entries keyed by the full versioned accession (each version tracked on its
    own), current = {base: accession} (derived, rewritten on save). Schema 1 files are migrated on load."""
    if not path.exists():
        return {"schema": 2, "entries": {}, "current": {}}
    m = json.loads(path.read_text(encoding="utf-8"))
    if int(m.get("schema", 1)) < 2:
        m = migrate_manifest(m)
    m.setdefault("entries", {})
    m["current"] = dlcore.current_pointers(m["entries"])
    return m


def save_manifest(m, out):
    m["updated_at"] = now()
    m["current"] = dlcore.current_pointers(m["entries"])
    tmp = out / "manifest.json.tmp"
    tmp.write_text(json.dumps(m, indent=1, ensure_ascii=False), encoding="utf-8")
    tmp.replace(out / "manifest.json")
    cols = ["base", "accession", "version", "status", "organism", "formats", "formats_absent", "n_files", "bytes",
            "downloaded_at", "engine", "note"]
    rows = []
    for key, e in sorted(m["entries"].items()):
        rows.append({"base": dlcore.entry_base(key, e), "accession": e.get("accession"), "version": e.get("version"),
                     "status": e.get("status"), "organism": e.get("organism", ""),
                     "formats": ",".join(sorted({f["format"] for f in e.get("files", [])})),
                     "formats_absent": ",".join(e.get("formats_absent", [])), "n_files": len(e.get("files", [])),
                     "bytes": sum(f.get("bytes", 0) for f in e.get("files", [])),
                     "downloaded_at": e.get("downloaded_at", ""), "engine": e.get("engine", ""),
                     "note": e.get("note", "")})
    write_tsv(out / "manifest.tsv", cols, rows)


def write_tsv(path, cols, rows):
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: core.tsv_safe(v) for k, v in r.items()})
    tmp.replace(path)


def md5_file(path, opener=open):
    h = hashlib.md5()
    with opener(path, "rb") as f:
        for b in iter(lambda: f.read(CHUNK), b""):
            h.update(b)
    return h.hexdigest()


# ---------------------------------------------------------------- package sources
class ZipSource:
    """Members of a datasets zip, read without extracting to disk (no zip-slip possible)."""
    def __init__(self, path):
        self.zf = zipfile.ZipFile(path)

    def names(self):
        return [n for n in self.zf.namelist() if not n.endswith("/")]

    def open(self, name):
        return self.zf.open(name)

    def close(self):
        self.zf.close()


class DirSource:
    """An extracted / rehydrated package directory (contains md5sum.txt and ncbi_dataset/)."""
    def __init__(self, root):
        self.root = Path(root)

    def names(self):
        return [p.relative_to(self.root).as_posix() for p in self.root.rglob("*") if p.is_file()]

    def open(self, name):
        return open(self.root / name, "rb")

    def close(self):
        pass


def safe_extract(zpath, dest):
    """Extract a zip into dest, refusing absolute paths and '..' (zip-slip)."""
    dest = Path(dest).resolve()
    with zipfile.ZipFile(zpath) as zf:
        for n in zf.namelist():
            t = (dest / n).resolve()
            if not str(t).startswith(str(dest) + os.sep) and t != dest:
                raise RuntimeError(f"unsafe path in zip: {n!r}")
        zf.extractall(dest)


def package_lists(src, names, acc):
    """True when the package holds this accession: a data/<acc>/ member or a line of its
    assembly_data_report.jsonl. A package fetched for other accessions must never yield 'all formats absent'."""
    if any(n.split("/")[-2:-1] == [acc] for n in names):
        return True
    for n in names:
        if dlcore.classify_member(n) == "summary":
            with src.open(n) as f:
                for ln in f.read().splitlines():
                    if ln.strip() and json.loads(ln).get("accession") == acc:
                        return True
    return False


def collect(src, rec, args, out, covered=None):
    """Verify every wanted file against md5sum.txt and copy it to its final name.
    Returns (files, formats_absent). Raises RuntimeError on any md5 problem; nothing is renamed into place
    unless all wanted files verified. covered: the formats the package was requested with (None = unknown);
    a wanted format the package was not requested with is an error, never 'absent at NCBI'."""
    names = src.names()
    if "md5sum.txt" not in names:
        raise RuntimeError("package has no md5sum.txt")
    with src.open("md5sum.txt") as f:
        md5s = dlcore.parse_md5(f.read().decode("utf-8", "replace"))
    acc = rec["accession"]
    if not package_lists(src, names, acc):
        raise RuntimeError(f"{acc} not in package (package fetched for other accessions)")
    found = {}
    for n in names:
        fmt = dlcore.classify_member(n)
        if fmt is None or fmt not in args.formats:
            continue
        if fmt != "summary" and n.split("/")[-2] != acc:
            continue
        found.setdefault(fmt, n)
    absent = [f for f in args.formats if f not in found]
    uncovered = [f for f in absent if covered is not None and f in dlcore.DATASETS_INCLUDE and f not in covered]
    if uncovered:
        raise RuntimeError(f"package was fetched without {','.join(uncovered)}; not recording as absent at NCBI")
    staged, files = [], []
    try:
        for fmt, n in sorted(found.items()):
            if n not in md5s:
                raise RuntimeError(f"{n} not listed in md5sum.txt (unverifiable)")
            d = out / dlcore.target_dir(rec, fmt, args.layout)
            d.mkdir(parents=True, exist_ok=True)
            final = d / (dlcore.target_name(rec, fmt, n, args.rename) + (".gz" if args.gzip else ""))
            tmp = final.with_name(final.name + ".part")
            h, size = hashlib.md5(), 0
            fout = gzip.open(tmp, "wb") if args.gzip else open(tmp, "wb")
            with src.open(n) as fin, fout:
                if fmt == "summary":
                    data = fin.read()
                    h.update(data)
                    lines = [ln for ln in data.splitlines(True) if ln.strip()
                             and json.loads(ln).get("accession") == acc]
                    body = b"".join(lines)
                    fout.write(body)
                    size = len(body)
                else:
                    for b in iter(lambda: fin.read(CHUNK), b""):
                        h.update(b)
                        fout.write(b)
                        size += len(b)
            staged.append(tmp)
            if h.hexdigest() != md5s[n]:
                raise RuntimeError(f"md5 mismatch for {n}: {h.hexdigest()} != {md5s[n]}")
            files.append({"format": fmt, "path": str(final.relative_to(out)), "source": n, "ncbi_md5": md5s[n],
                          "bytes_uncompressed": size, "tmp": tmp, "final": final})
    except Exception:
        for t in staged:
            if t.exists():
                t.unlink()
        raise
    for f in files:
        f.pop("tmp").replace(f["final"])
        final = f.pop("final")
        f["bytes"] = final.stat().st_size
        # md5 of the file as written: the summary is cut down to this assembly's line, so the package md5
        # (kept in ncbi_md5) does not describe it
        f["md5"] = f["ncbi_md5"] if not args.gzip and f["format"] != "summary" else md5_file(final)
    return files, absent


# ---------------------------------------------------------------- engines
def download_url(opener, url, dest, api_key, timeout=120):
    tmp = Path(str(dest) + ".part")
    h = {"User-Agent": f"ncbi_genome_download/{__version__}"}
    if api_key:
        h["api-key"] = api_key
    with opener.open(urllib.request.Request(url, headers=h), timeout=timeout) as r, open(tmp, "wb") as f:
        # fetch_h (rehydration) answers with Content-Encoding: gzip even when not asked; urllib does not decode it,
        # and md5sum.txt lists the md5 of the decoded file (docs/TROUBLESHOOTING.md E4)
        enc = (r.headers.get("Content-Encoding") or "").strip().lower()
        src = gzip.GzipFile(fileobj=r) if enc in ("gzip", "x-gzip") else r
        shutil.copyfileobj(src, f, CHUNK)
    tmp.replace(dest)


def rest_url(accs, formats, hydrated=True):
    q = [("include_annotation_type", t) for t in dlcore.rest_include(formats)]
    q.append(("hydrated", "FULLY_HYDRATED" if hydrated else "DATA_REPORT_ONLY"))
    return (DATASETS + "genome/accession/" + ",".join(urllib.parse.quote(a) for a in accs) + "/download?"
            + urllib.parse.urlencode(q))


def find_datasets(args):
    if args.datasets:
        return [args.datasets]
    p = shutil.which("datasets")
    if p:
        return [p]
    cand = Path.home() / "miniforge3" / "envs" / args.ncbi_datasets_env / "bin" / "datasets"
    if cand.exists():
        return [str(cand)]
    if shutil.which("conda"):
        return ["conda", "run", "-n", args.ncbi_datasets_env, "datasets"]
    raise UsageError("datasets CLI not found; give --datasets PATH or use --engine http")


def key_env(args):
    """Child environment; the API key goes via NCBI_API_KEY, never argv (visible in ps / run_summary.json)."""
    env = child_env(args.allow_proxy)
    if args.api_key:
        env["NCBI_API_KEY"] = args.api_key
    return env


def redact_argv(argv):
    """Copy of argv with the values of --api-key / --email removed."""
    out, skip = [], False
    for tok in argv:
        if skip:
            out.append("<redacted>"); skip = False
        elif tok in ("--api-key", "--email"):
            out.append(tok); skip = True
        elif tok.startswith(("--api-key=", "--email=")):
            out.append(tok.split("=", 1)[0] + "=<redacted>")
        else:
            out.append(tok)
    return out


def datasets_download(args, accs, zpath, dehydrated=False):
    inc = ",".join(dlcore.DATASETS_INCLUDE[f] for f in args.formats if f in dlcore.DATASETS_INCLUDE) or "none"
    cmd = find_datasets(args) + ["download", "genome", "accession"] + accs + [
        "--include", inc, "--filename", str(zpath) + ".part", "--no-progressbar"]
    if dehydrated:
        cmd.append("--dehydrated")
    r = subprocess.run(cmd, env=key_env(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       universal_newlines=True)
    if r.returncode != 0:
        raise RuntimeError(f"datasets exit {r.returncode}: {r.stdout.strip()[-300:]}")
    Path(str(zpath) + ".part").replace(zpath)


def package_request(accs, formats):
    """What a package was fetched for: accessions and datasets include types (summary is always present)."""
    return {"accessions": sorted(accs), "include": sorted(f for f in formats if f in dlcore.DATASETS_INCLUDE)}


def request_path(p):
    return Path(str(p) + ".request.json")


def read_request(p):
    try:
        return json.loads(request_path(p).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def write_request(p, req):
    rp = request_path(p)
    tmp = Path(str(rp) + ".tmp")
    tmp.write_text(json.dumps(req), encoding="utf-8")
    tmp.replace(rp)


def request_covers(req, accs, formats):
    want = package_request(accs, formats)
    return (req is not None and set(want["accessions"]) <= set(req.get("accessions", []))
            and set(want["include"]) <= set(req.get("include", [])))


def drop_package(zpath):
    for p in (zpath, request_path(zpath)):
        if p.exists():
            p.unlink()


def fetch_package(args, opener, acc, zpath):
    """Reuse a cached zip only when its request record covers this accession and every wanted format; a zip
    without a record (older versions, v9.3) only when it holds a file of every wanted format."""
    if zpath.exists():
        try:
            with zipfile.ZipFile(zpath) as zf:
                names = zf.namelist()
        except zipfile.BadZipFile:
            names = []
        if "md5sum.txt" in names:
            req = read_request(zpath)
            if request_covers(req, [acc], args.formats):
                return "reused"
            have = {dlcore.classify_member(n) for n in names if n.split("/")[-2:-1] == [acc]}
            if req is None and all(f in have for f in args.formats if f in dlcore.DATASETS_INCLUDE):
                return "reused"
        drop_package(zpath)
    if args.engine == "datasets":
        datasets_download(args, [acc], zpath)
    else:
        download_url(opener, rest_url([acc], args.formats), zpath, args.api_key)
    write_request(zpath, package_request([acc], args.formats))
    return "downloaded"


def rehydrate(args, opener, pkg_dir):
    """Fetch the files listed in ncbi_dataset/fetch.txt (dehydrated package). Files already present and
    matching md5sum.txt are skipped, so an interrupted rehydration resumes file by file."""
    if args.engine == "datasets":
        cmd = find_datasets(args) + ["rehydrate", "--directory", str(pkg_dir), "--max-workers",
                                     str(max(1, args.threads)), "--no-progressbar"]
        r = subprocess.run(cmd, env=key_env(args), stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           universal_newlines=True)
        if r.returncode != 0:
            raise RuntimeError(f"datasets rehydrate exit {r.returncode}: {r.stdout.strip()[-300:]}")
        return
    md5s = dlcore.parse_md5((pkg_dir / "md5sum.txt").read_text(encoding="utf-8"))
    jobs = []
    for ln in (pkg_dir / "ncbi_dataset" / "fetch.txt").read_text(encoding="utf-8").splitlines():
        p = ln.split("\t")
        if len(p) < 3:
            continue
        rel = "ncbi_dataset/" + p[2].strip()
        dest = (pkg_dir / rel).resolve()
        if not str(dest).startswith(str(pkg_dir.resolve()) + os.sep):
            raise RuntimeError(f"unsafe path in fetch.txt: {p[2]!r}")
        if dest.exists() and rel in md5s and md5_file(dest) == md5s[rel]:
            continue
        jobs.append((p[0].strip(), dest))

    def one(job):
        url, dest = job
        dest.parent.mkdir(parents=True, exist_ok=True)
        last = None
        for i in range(args.retries):
            try:
                download_url(opener, url, dest, args.api_key, timeout=300)
                return
            except Exception as e:
                last = e
                time.sleep(min(60, 5 * 2 ** i))
        raise RuntimeError(f"rehydrate {dest.name}: {last}")
    with ThreadPoolExecutor(max(1, args.threads)) as ex:
        for f in as_completed([ex.submit(one, j) for j in jobs]):
            f.result()


# ---------------------------------------------------------------- per-assembly work
def file_ok_fn(out, verify):
    def ok(path, md5):
        p = out / path
        if not p.exists() or p.stat().st_size == 0:
            return False
        return md5_file(p) == md5 if verify and md5 else True
    return ok


def supersede_older(m, sel, out, args):
    """Forward-only supersession after the downloads: an entry is superseded when a higher version of the same
    assembly is selected and complete, and the entry itself is not selected (--versions all keeps both)."""
    sel_acc = {r["accession"] for r in sel}
    newest = {}
    for r in sel:
        e = m["entries"].get(r["accession"])
        if e and e.get("status") == "complete" and r["version"] is not None and \
                (r["base"] not in newest or r["version"] > newest[r["base"]]["version"]):
            newest[r["base"]] = r
    changed = False
    for acc, e in m["entries"].items():
        new = newest.get(dlcore.entry_base(acc, e))
        v = dlcore._ver(e)
        if new is None or acc in sel_acc or e.get("status") == "superseded" or v is None or v >= new["version"]:
            continue
        e.update(status="superseded", superseded_by=new["accession"], superseded_at=now())
        changed = True
        if args.on_superseded == "move":
            moved = []
            for f in e.get("files", []):
                src = out / f["path"]
                if src.exists():
                    dst = out / "_superseded" / f["path"]
                    dst.parent.mkdir(parents=True, exist_ok=True)
                    src.replace(dst)
                    moved.append(f"{src} -> {dst}")
                    f["path"] = str(dst.relative_to(out))
            with open(out / "file_actions.log", "a", encoding="utf-8") as fh:
                for x in moved:
                    fh.write(f"{now()}\tmove_superseded\t{x}\n")
    return changed


def record_entry(m, rec, files, absent, engine, action, out, args):
    with LOCK:
        old = m["entries"].get(rec["accession"])
        keep = []
        if old:
            newfmt = {f["format"] for f in files}
            keep = [f for f in old.get("files", []) if f["format"] not in newfmt]
        m["entries"][rec["accession"]] = {
            "accession": rec["accession"], "base": rec["base"], "version": rec["version"], "organism": rec["organism"],
            "species": rec["species"], "tax_id": rec["tax_id"], "status": "complete",
            "files": keep + files, "formats_requested": args.formats, "formats_absent": absent,
            "downloaded_at": now(), "engine": args.engine + ("+dehydrated" if args.dehydrated else ""),
            "action": action, "ncbi_release_date": rec["release_date"]}
        save_manifest(m, out)


def mark_failed(m, rec, err, out):
    with LOCK:
        e = m["entries"].get(rec["accession"])
        if e:
            e["note"] = f"last attempt failed: {err}"[:300]
            if e.get("status") != "complete":
                e["status"] = "incomplete"
        else:
            m["entries"][rec["accession"]] = {"accession": rec["accession"], "base": rec["base"],
                                         "version": rec["version"],
                                         "organism": rec["organism"], "status": "incomplete", "files": [],
                                         "note": f"failed: {err}"[:300]}
        save_manifest(m, out)


def do_one(args, opener, rec, action, m, out, work):
    acc = rec["accession"]
    zpath = work / f"{acc}.zip"
    last = None
    for i in range(args.retries):
        try:
            how = "reused"
            if args.stage_download:
                how = fetch_package(args, opener, acc, zpath)
            if not args.stage_collect:
                return acc, "ok", f"zip {how}"
            if args.stage_extract:
                xdir = work / f"{acc}{args.suffix2_unzip_results}"
                if xdir.exists():
                    shutil.rmtree(xdir)            # our own previous extraction of this accession
                safe_extract(zpath, xdir)
                src = DirSource(xdir)
            else:
                src = ZipSource(zpath)
            req = read_request(zpath)
            if req is not None and acc not in req.get("accessions", []):
                raise RuntimeError(f"{zpath.name} was fetched for {req.get('accessions')}, not {acc}")
            try:
                files, absent = collect(src, rec, args, out, None if req is None else req.get("include", []))
            finally:
                src.close()
            record_entry(m, rec, files, absent, args.engine, action, out, args)
            if not args.keep_work:
                if zpath.exists() and args.stage_download:
                    drop_package(zpath)
                if args.stage_extract and args.if_remove_temples:
                    shutil.rmtree(work / f"{acc}{args.suffix2_unzip_results}", ignore_errors=True)
            return acc, "ok", f"{len(files)} files" + (f"; absent at NCBI: {','.join(absent)}" if absent else "")
        except UsageError:
            raise
        except Exception as e:
            last = f"{type(e).__name__}: {e}"
            log(f"  {acc}: attempt {i + 1}/{args.retries} failed: {last[:200]}")
            if zpath.exists() and ("md5" in last or "BadZip" in last or "zip" in last.lower()):
                drop_package(zpath)                # corrupt package: fetch again
            if i < args.retries - 1:
                time.sleep(min(60, args.retry_wait * 2 ** i))
    mark_failed(m, rec, last, out)
    return acc, "failed", last


def do_dehydrated(args, opener, todo, m, out, work):
    """One dehydrated package per batch of 100 accessions, rehydrated file by file (resumable).
    The batch directory is named after a hash of its accessions and formats and has a request record
    (<dir>.request.json, written after extraction), so a cached batch is reused only for the same request."""
    results = []
    recs = [r for r, _ in todo]
    for bi in range(0, len(recs), 100):
        batch = recs[bi:bi + 100]
        accs = [r["accession"] for r in batch]
        req = package_request(accs, args.formats)
        tag = (f"dehydrated_{bi // 100 + 1:04d}_"
               + hashlib.sha1(json.dumps(req, sort_keys=True).encode()).hexdigest()[:10])
        zpath, pdir = work / f"{tag}.zip", work / tag
        try:
            if not (pdir.exists() and read_request(pdir) == req):
                if pdir.exists():
                    shutil.rmtree(pdir)           # interrupted extraction (no request record yet)
                if args.engine == "datasets":
                    datasets_download(args, accs, zpath, dehydrated=True)
                else:
                    download_url(opener, rest_url(accs, args.formats, hydrated=False), zpath, args.api_key)
                safe_extract(zpath, pdir)
                write_request(pdir, req)
            rehydrate(args, opener, pdir)
        except Exception as e:
            for r in batch:
                mark_failed(m, r, str(e), out)
                results.append((r["accession"], "failed", f"{type(e).__name__}: {e}"))
            continue
        acts = dict((r["accession"], a) for r, a in todo)
        for r in batch:
            src = DirSource(pdir)
            try:
                files, absent = collect(src, r, args, out, req["include"])
                record_entry(m, r, files, absent, args.engine, acts[r["accession"]], out, args)
                results.append((r["accession"], "ok", f"{len(files)} files"))
            except Exception as e:
                mark_failed(m, r, str(e), out)
                results.append((r["accession"], "failed", f"{type(e).__name__}: {e}"))
        if not args.keep_work and all(x[1] == "ok" for x in results[-len(batch):]):
            shutil.rmtree(pdir, ignore_errors=True)
            drop_package(pdir)
            if zpath.exists():
                zpath.unlink()
    return results


def fetch_mito(cl, args, sel, out, m, file_ok=None):
    """Mitogenome FASTA / GenBank of the inventory's mito_accession (same sample only unless allowed).
    Planned on its own, independent of the genome downloads: a kind already held for the same mitogenome
    accession (and passing file_ok) is skipped. Returns (rows, failed) with failed = ["acc:kind", ...]."""
    rows, failed = [], []
    file_ok = file_ok or file_ok_fn(out, False)
    for r in sel:
        inv = r["inv"] or {}
        macc, src = inv.get("mito_accession", ""), inv.get("mito_source_derived", "")
        if not macc:
            rows.append((r["accession"], "", "no mitogenome in inventory"))
            continue
        if not src.startswith("same sample") and not args.mito_allow_substitute:
            rows.append((r["accession"], macc, f"skipped: {src or 'source unknown'} (use --mito-allow-substitute)"))
            continue
        for kind in args.mito:
            held = next((f for f in (m["entries"].get(r["accession"]) or {}).get("files", [])
                         if f["format"] == "mito-" + kind and f.get("source") == macc), None)
            if held and file_ok(held["path"], held.get("md5")):
                rows.append((r["accession"], macc, f"{kind} present"))
                continue
            rettype, ext, head = {"fasta": ("fasta", "_mito.fasta", ">"), "gb": ("gb", "_mito.gb", "LOCUS")}[kind]
            try:
                text = cl.efetch_ids("nuccore", [macc], rettype=rettype, retmode="text")
                if not text.lstrip().startswith(head):
                    raise RuntimeError(f"unexpected {rettype} response")
                d = out / dlcore.target_dir(r, "genome", args.layout)
                d.mkdir(parents=True, exist_ok=True)
                stem = dlcore.target_name(r, "genome", "x", "species" if args.rename == "species" else "accession")
                final = d / (stem.replace("_genomic.fna", "") + f"_{macc}" + ext + (".gz" if args.gzip else ""))
                data = text.encode()
                tmp = final.with_name(final.name + ".part")
                with (gzip.open(tmp, "wb") if args.gzip else open(tmp, "wb")) as f:
                    f.write(data)
                tmp.replace(final)
                with LOCK:
                    e = m["entries"].get(r["accession"])
                    if e:
                        e["files"] = [f for f in e["files"] if f["format"] != "mito-" + kind] + [
                            {"format": "mito-" + kind, "path": str(final.relative_to(out)), "source": macc,
                             "md5": md5_file(final), "bytes": final.stat().st_size, "note": src}]
                rows.append((r["accession"], macc, f"{kind} ok ({src})"))
            except Exception as e:
                rows.append((r["accession"], macc, f"{kind} failed: {e}"))
                failed.append(f"{r['accession']}:{kind}")
    save_manifest(m, out)
    write_tsv(out / "mito_report.tsv", ["assembly", "mito_accession", "result"],
              [dict(zip(["assembly", "mito_accession", "result"], x)) for x in rows])
    return rows, failed


# ---------------------------------------------------------------- CLI
# presets (docs/CLI_DESIGN.md section 3): each is an option list; its values become argparse defaults,
# so any flag on the command line replaces that one value.
_BEST = ["--best-per-species", "--source", "prefer-refseq", "--versions", "latest", "--exclude-atypical",
         "--exclude-mag", "--exclude-contaminated", "--exclude-alternate", "--exclude-mito-only"]
PRESETS = {
    "reference": ["--refseq-category", "reference", "--source", "prefer-refseq", "--versions", "latest",
                  "--exclude-atypical"],
    "best": _BEST,
    "chromosome": _BEST + ["-l", "complete,chromosome"],
    "annotated": _BEST + ["--annotated", "yes", "-F", "genome,gff3,protein,cds,rna,summary"],
    "phylo": _BEST + ["-F", "genome,protein,summary", "--gzip", "--rename", "species"],
    "mirror": ["--source", "all", "--versions", "latest", "-F", "genome,gff3,gbff,protein,summary",
               "--on-superseded", "move"],
}
# options listed in the default -h (the rest: --help-all)
SHORT_HELP = {"taxon_pos", "taxon_opt", "inputfile", "inventory", "out", "preset", "source", "assembly_level",
              "include", "species", "best_per_species", "mito", "threads", "dry_run", "ncbi_proxy", "help_all",
              "version"}
EXAMPLES = """
Examples:
  genome_download.py Siboglinidae --preset chromosome -n
  genome_download.py -i acc.txt -F genome,gff3
  genome_download.py Annelida --require-data HiFi --mito fasta     # <taxon>_genome_inventory/ picked up automatically
  genome_download.py -i acc.txt -o out --mode all --include genome,gbff,gff3   # old v9.3 line, still works
"""


def preset_table():
    return "\n".join(f"  {k:<11} {' '.join(v)}" for k, v in PRESETS.items())


def preset_defaults(name):
    p0 = build_parser(presets=False)
    ns = p0.parse_args(PRESETS[name])
    return {k: v for k, v in vars(ns).items() if v != p0.get_default(k)}


def build_parser(full=False, presets=True):
    p = argparse.ArgumentParser(description=__doc__ if full else __doc__.split("\n\n")[0] + "\n(--help-all: every option)",
                                formatter_class=argparse.RawDescriptionHelpFormatter,
                                allow_abbrev=False, add_help=False,   # abbreviations would bypass redact_argv
                                epilog=(EXAMPLES + """
Legacy spellings still accepted: --output_dir (= -o), --max_tasks (= -j), --input2_extract (= --work-dir),
--allow-proxy (= --ncbi-proxy env), -kfs/--keep_files_in_subdir, --formats (= --include). Presets:
""" + preset_table()) if full else EXAMPLES)
    p.add_argument("-h", "--help", action="help", help="short help (--help-all: every option)")
    p.add_argument("--help-all", action="store_true", help="show every option, grouped")
    g = p.add_argument_group("input (one of)")
    g.add_argument("taxon_pos", nargs="?", metavar="TAXON", help="taxon name or NCBI taxid (all descendants)")
    g.add_argument("-t", "--taxon", dest="taxon_opt", metavar="TAXON", help="same as the positional TAXON")
    g.add_argument("-i", "--inputfile", help="accession list file (one per line; old v9.3 input)")
    g.add_argument("--accessions", help="comma-separated accessions")
    g.add_argument("--inventory", help="<taxon>_assemblies.tsv from genome_inventory.py (default: picked up from "
                                       "./<taxon>_genome_inventory/ when it exists)")
    g.add_argument("--no-inventory", action="store_true", help="do not pick up an existing inventory automatically")
    p.add_argument("-o", "--out", dest="out", help="output directory (default: <taxon>_genomes, or "
                                                   "<inputfile stem>_genomes)")
    p.add_argument("--output_dir", dest="out", default=argparse.SUPPRESS, help=argparse.SUPPRESS)
    if presets:
        p.add_argument("--preset", choices=sorted(PRESETS) + ["list"],
                       help="ready-made filter set: " + ", ".join(PRESETS) + " (list = show them); "
                            "explicit flags override it")
    f = p.add_argument_group("filters")
    f.add_argument("-s", "--source", choices=["refseq", "genbank", "all", "prefer-refseq", "prefer-genbank"],
                   help="default: prefer-refseq for taxon/inventory, all for accession lists")
    f.add_argument("--versions", choices=["latest", "all"],
                   help="default: latest for taxon/inventory, all (= exactly as listed) for accession lists")
    f.add_argument("-l", "--assembly-level", help="comma list: complete,chromosome,scaffold,contig "
                                                  "(also 'complete genome', 'all')")
    f.add_argument("--refseq-category", help="reference (= RefSeq 'reference genome') or na")
    for x in ("atypical", "mag", "contaminated", "alternate", "mito-only", "ani-failed"):
        f.add_argument(f"--exclude-{x}", action="store_true")
    f.add_argument("--released-after", help="YYYY-MM-DD (inclusive)")
    f.add_argument("--released-before", help="YYYY-MM-DD (inclusive)")
    f.add_argument("--min-size", help="total sequence length, e.g. 50M")
    f.add_argument("--max-size")
    f.add_argument("--max-contigs", type=int)
    f.add_argument("--min-contig-n50", help="bp, k/M suffix allowed")
    f.add_argument("--min-scaffold-n50")
    f.add_argument("--min-busco", help="BUSCO complete, 90 or 0.9")
    f.add_argument("--min-checkm-completeness", help="percent or fraction")
    f.add_argument("--max-checkm-contamination", help="percent or fraction")
    f.add_argument("--if-missing", choices=["drop", "keep"], default="drop",
                   help="record lacking a value a numeric/date filter needs: drop (default) or keep (noted)")
    f.add_argument("--annotated", choices=["any", "yes", "no"], default="any")
    f.add_argument("--species", help="names (comma list or @file); exact name or name + infraspecific part")
    f.add_argument("--exclude-species")
    f.add_argument("--fuzzy-names", action="store_true", help="species names match as substrings")
    f.add_argument("-g", "--genus", help="genera (comma list or @file), exact genus; with --fuzzy-names substring")
    f.add_argument("-T", "--taxids", help="taxids (comma or @file); matches the taxid or any ancestor")
    f.add_argument("--exclude-taxids")
    f.add_argument("--exclude-accessions", help="accessions (comma or @file); unversioned = all versions; "
                                                "the GCA/GCF twin is excluded too")
    f.add_argument("--best-per-species", action="store_true", help="= --max-per-species 1")
    f.add_argument("--max-per-species", type=int)
    f.add_argument("--max-per-genus", type=int)
    f.add_argument("--require-data", help="inventory data types, e.g. HiFi,Hi-C (needs --inventory)")
    f.add_argument("--same-sample-mito", action="store_true", help="inventory has a same-sample mitogenome")
    f.add_argument("--where", action="append", help="inventory column test COL=V COL!=V COL~RE COL>=N COL<=N")
    f.add_argument("--server-prefilter", action="store_true",
                   help="also pass --source refseq/genbank, --exclude-atypical and --exclude-mag to the Datasets "
                        "query (smaller download for huge taxa; those records then miss from filter_reasons.tsv)")
    o = p.add_argument_group("files")
    o.add_argument("-F", "-f", "--include", "--formats", dest="include", default="genome,gff3,gbff,summary",
                   help=f"comma list of {','.join(dlcore.FORMATS)} (gff = gff3); default genome,gff3,gbff,summary")
    o.add_argument("--gzip", action="store_true", help="gzip the collected files")
    o.add_argument("--layout", choices=["flat", "by-assembly", "by-format"])
    o.add_argument("-kfs", "--keep_files_in_subdir", action="store_true", help="= --layout by-assembly (v9.3)")
    o.add_argument("--rename", choices=["accession", "species", "legacy"],
                   help="file names: accession (default), species (Genus_species_ACC), legacy (v9.3 names)")
    o.add_argument("--mito", help="fasta,gb: inventory mitogenome of each selected assembly (needs --inventory)")
    o.add_argument("--mito-allow-substitute", action="store_true", help="also same-name SUBSTITUTE mitogenomes")
    d = p.add_argument_group("download")
    d.add_argument("--engine", choices=["http", "datasets"], default="http",
                   help="http: Datasets v2 REST via urllib (default); datasets: the datasets CLI")
    d.add_argument("--datasets", help="path of the datasets binary")
    d.add_argument("--ncbi_datasets_env", default="ncbi_datasets", help="conda env holding datasets (v9.3)")
    d.add_argument("--dehydrated", action="store_true", help="dehydrated package + rehydrate (large batches)")
    d.add_argument("-j", "--threads", dest="threads", type=int, default=3)
    d.add_argument("--max_tasks", dest="threads", type=int, default=argparse.SUPPRESS, help=argparse.SUPPRESS)
    d.add_argument("-r", "--retries", type=int, default=3, help="attempts per assembly")
    d.add_argument("--retry-wait", type=float, default=5, help="seconds, doubled per attempt (max 60)")
    d.add_argument("--auto_retry", action="store_true", help="v9.3: add --max_auto_retries attempts")
    d.add_argument("--max_auto_retries", type=int, default=5)
    d.add_argument("--work-dir", dest="work_dir", help="zips / extraction (default <out>/_work)")
    d.add_argument("--input2_extract", dest="work_dir", default=argparse.SUPPRESS, help=argparse.SUPPRESS)
    d.add_argument("--keep-work", action="store_true", help="keep zips / extracted packages")
    d.add_argument("--remove_zip", action="store_true", help="v9.3 compatibility (zips are removed by default)")
    d.add_argument("--suffix2_unzip_results", default="_extracted")
    d.add_argument("--if_remove_temples", type=lambda s: s.lower() not in ("false", "0", "no"), default=True)
    d.add_argument("--which_files_are_temples", default="_extracted,.zip.part,.__tmp__.zip",
                   help="accepted for v9.3 compatibility; temporary names are fixed now")
    d.add_argument("--deduplicate_input", action="store_true", help="v9.3 compatibility (always done)")
    d.add_argument("--mode", choices=["only_download", "only_unzip", "only_collect", "all"],
                   help="v9.3 stages; implies --rename legacy, --layout flat (or -kfs) and keeps zips")
    d.add_argument("--on-superseded", choices=["keep", "move"], default="keep",
                   help="files of a replaced version: keep in place (default) or move to <out>/_superseded/")
    d.add_argument("--verify-existing", action="store_true", help="re-check md5 of files already downloaded")
    d.add_argument("-n", "--dry-run", action="store_true", help="select and plan only, download nothing")
    d.add_argument("--ncbi-proxy", choices=["auto", "direct", "env"], default="direct",
                   help="direct (default): proxy variables ignored everywhere; auto: metadata queries try direct, then "
                        "the environment proxy (WARNING), file downloads always direct; env: proxy for both")
    d.add_argument("--allow-proxy", dest="ncbi_proxy", action="store_const", const="env", default=argparse.SUPPRESS,
                   help=argparse.SUPPRESS)
    d.add_argument("--direct-check", action="store_true", help="run 'direct-download check' first; exit 4 if it fails")
    d.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"), help="else $NCBI_API_KEY")
    d.add_argument("--email", default=os.environ.get("NCBI_EMAIL"))
    p.add_argument("--version", action="version", version=__version__)
    if not full:     # short -h lists 15 options; --help-all (full=True) lists everything
        for act in p._actions:
            if act.dest not in SHORT_HELP and act.dest != "help":
                act.help = argparse.SUPPRESS
    return p


def filters_from_args(a, opener=open):
    lst = lambda s: dlcore.read_list(s, opener)
    return dlcore.Filters(
        source=a.source, versions=a.versions,
        levels=lst(a.assembly_level) or None, refseq_category=lst(a.refseq_category) or None,
        exclude_atypical=a.exclude_atypical, exclude_mag=a.exclude_mag, exclude_contaminated=a.exclude_contaminated,
        exclude_alternate=a.exclude_alternate, exclude_mito_only=a.exclude_mito_only,
        exclude_ani_failed=a.exclude_ani_failed, released_after=a.released_after, released_before=a.released_before,
        min_size=dlcore.parse_size(a.min_size), max_size=dlcore.parse_size(a.max_size), max_contigs=a.max_contigs,
        min_contig_n50=dlcore.parse_size(a.min_contig_n50), min_scaffold_n50=dlcore.parse_size(a.min_scaffold_n50),
        min_busco=dlcore.parse_fraction(a.min_busco),
        min_checkm_completeness=dlcore.parse_fraction(a.min_checkm_completeness),
        max_checkm_contamination=dlcore.parse_fraction(a.max_checkm_contamination),
        annotated=a.annotated, species=lst(a.species), exclude_species=lst(a.exclude_species),
        genus=lst(a.genus), fuzzy_names=a.fuzzy_names, taxids=lst(a.taxids), exclude_taxids=lst(a.exclude_taxids),
        exclude_accessions=lst(a.exclude_accessions), if_missing=a.if_missing,
        require_data=lst(a.require_data), same_sample_mito=a.same_sample_mito, where=a.where or (),
        max_per_species=1 if a.best_per_species else a.max_per_species, max_per_genus=a.max_per_genus)


def normalise_args(a):
    """Input checks and v9.3 defaults. Raises UsageError."""
    a.allow_proxy = a.ncbi_proxy == "env"          # proxy for file downloads only with 'env'; 'auto' = metadata only
    a.auto_inventory = None
    if a.taxon_pos and a.taxon_opt and a.taxon_pos != a.taxon_opt:
        raise UsageError(f"TAXON {a.taxon_pos!r} and -t {a.taxon_opt!r} differ")
    a.taxon = a.taxon_pos or a.taxon_opt
    if a.taxon and (a.inputfile or a.accessions):
        raise UsageError("a TAXON cannot be combined with -i/--accessions (TAXON is not a project name here)")
    if a.taxon and os.path.isfile(a.taxon):
        raise UsageError(f"{a.taxon!r} is a file: use -i {a.taxon} for an accession list")
    n_in = sum(bool(x) for x in (a.taxon, a.inputfile or a.accessions, a.inventory))
    if n_in != 1:
        raise UsageError("give exactly one input: TAXON (or -t), -i/--inputfile (or --accessions), or --inventory")
    if a.out is None:
        base = a.taxon or Path(a.inputfile or a.inventory or "accessions").stem
        a.out = re.sub(r"[^\w.\-]+", "_", base.strip()).strip("_") + "_genomes"
    if a.taxon and not a.no_inventory:       # an inventory of this taxon in the cwd narrows the run to its rows
        tx = re.sub(r"[^\w.\-]+", "_", a.taxon.strip())
        cand = Path(f"{tx}_genome_inventory") / f"{tx}_assemblies.tsv"
        if cand.is_file():
            a.auto_inventory, a.inventory, a.taxon = str(cand), str(cand), None
    if a.inputfile and a.accessions:
        raise UsageError("give -i/--inputfile or --accessions, not both")
    a.input_kind = "taxon" if a.taxon else "inventory" if a.inventory else "accessions"
    if a.source is None:
        a.source = "all" if a.input_kind == "accessions" else "prefer-refseq"
    if a.versions is None:
        a.versions = "all" if a.input_kind == "accessions" else "latest"
    a.formats = dlcore.parse_formats(a.include)
    if not a.formats:
        raise UsageError("--include selects no format")
    if a.mito:
        a.mito = [x for x in dlcore.read_list(a.mito)]
        for x in a.mito:
            if x not in ("fasta", "gb"):
                raise UsageError("--mito takes fasta and/or gb")
        if not a.inventory:
            raise UsageError("--mito needs --inventory (the mitogenome accession comes from the inventory)")
    if (a.require_data or a.same_sample_mito or a.where) and not a.inventory:
        raise UsageError("--require-data / --same-sample-mito / --where need --inventory")
    if a.retries < 1 or a.threads < 1:
        raise UsageError("--retries and --threads must be >= 1")
    if a.auto_retry:
        a.retries += a.max_auto_retries
    legacy = a.mode is not None
    if a.layout is None:
        a.layout = "by-assembly" if a.keep_files_in_subdir else "flat"
    if a.rename is None:
        a.rename = "legacy" if legacy else "accession"
    mode = a.mode or "all"
    a.stage_download = mode in ("only_download", "all")
    a.stage_extract = legacy and mode in ("only_unzip", "all")   # v9.3 extracted to <acc>_extracted/
    a.stage_collect = mode in ("only_collect", "only_unzip", "all") if legacy else True
    if legacy and mode == "only_collect":
        a.stage_extract = False
    if legacy:
        a.keep_work = a.keep_work or not a.remove_zip
    if a.dehydrated and legacy:
        raise UsageError("--dehydrated cannot be combined with --mode")
    if a.gzip and a.rename == "legacy":
        pass
    return a


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    if "--help-all" in argv:
        build_parser(full=True).print_help()
        return 0
    p = build_parser()
    preset = None
    for i, tok in enumerate(argv):          # preset values become defaults; flags given explicitly still win
        if tok == "--preset" and i + 1 < len(argv):
            preset = argv[i + 1]
        elif tok.startswith("--preset="):
            preset = tok.split("=", 1)[1]
    if preset == "list":
        print("presets (explicit flags override a preset's value):\n" + preset_table())
        return 0
    if preset in PRESETS:
        p.set_defaults(**preset_defaults(preset))
    else:
        preset = None
    a = p.parse_args(argv)
    try:
        normalise_args(a)
        F = filters_from_args(a)
    except (UsageError, OSError) as e:
        log(f"usage error: {e}")
        return EXIT_USAGE
    out = Path(a.out)
    if a.auto_inventory:
        log(f"inventory picked up: {a.auto_inventory} (dated "
            f"{datetime.date.fromtimestamp(os.path.getmtime(a.auto_inventory))}); --no-inventory to ignore")
    if preset:
        log(f"preset {preset}: " + " ".join(PRESETS[preset]) + "  (explicit flags override)")
    out.mkdir(parents=True, exist_ok=True)
    work = Path(a.work_dir) if a.work_dir else (out if a.mode else out / "_work")
    started = now()
    summary = {"tool": "genome_download.py", "version": __version__, "started": started,
               "argv": redact_argv(sys.argv[1:] if argv is None else list(argv)), "out": str(out),
               "direct": not a.allow_proxy, "ncbi_proxy": a.ncbi_proxy, "engine": a.engine, "dry_run": a.dry_run,
               "preset": preset, "preset_expanded": " ".join(PRESETS[preset]) if preset else None,
               "auto_inventory": a.auto_inventory}

    # ---- direct connection policy
    present = [k for k in PROXY_VARS if os.environ.get(k)]
    if a.allow_proxy:
        log("WARNING: --ncbi-proxy env; metadata and downloads may go through " + (", ".join(present) or "no proxy set"))
    elif present:
        log(f"direct mode: ignoring {', '.join(sorted(set(k.lower() for k in present)))} for all requests "
            f"(child processes get them removed and NO_PROXY=*)")
    if a.direct_check:
        dd = shutil.which("direct-download")
        r = subprocess.run([dd, "check"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           universal_newlines=True) if dd else None
        if r is None or r.returncode != 0:
            log("direct-download check failed: " + (r.stdout.strip()[-400:] if r else "tool not found"))
            return EXIT_DIRECT
        log("direct-download check: " + r.stdout.strip().splitlines()[-1][:200])
    opener = make_opener(a.allow_proxy)
    if a.ncbi_proxy == "auto":      # metadata only: direct first, environment proxy on connection failure
        transport = ncbi.fallback_transport(make_transport(make_opener(False), a.api_key),
                                            make_transport(make_opener(True), a.api_key), log)
        summary["proxy_fallbacks"] = transport.fallbacks
    else:
        transport = make_transport(opener, a.api_key)
    cl = Client(a.email, a.api_key, transport=transport)

    # ---- metadata
    meta = out / "_meta"
    meta.mkdir(exist_ok=True)
    inv, not_found, bad_lines = None, [], []
    try:
        if a.input_kind == "taxon":
            taxid = resolve_taxid(cl, a.taxon)
            log(f"{a.taxon} -> taxid {taxid}")
            server = {}
            if a.server_prefilter:
                if F.source in ("refseq", "genbank"):
                    server["filters.assembly_source"] = F.source
                if F.exclude_atypical:
                    server["filters.exclude_atypical"] = "true"
                if F.exclude_mag:
                    server["filters.is_metagenome_derived"] = "METAGENOME_DERIVED_EXCLUDE"
            reps = fetch_taxon_reports(cl, taxid, F.versions, server)
            summary["taxid"] = taxid
        else:
            if a.input_kind == "inventory":
                inv = dlcore.read_inventory(a.inventory)
                accs = list(inv)
            elif a.inputfile:
                with open(a.inputfile, encoding="utf-8") as fh:
                    accs, bad_lines = dlcore.read_accession_file(fh)
            else:
                accs, bad_lines = dlcore.read_accession_file(a.accessions.split(","))
            if bad_lines:
                log(f"{len(bad_lines)} input line(s) are not assembly accessions, ignored: {bad_lines[:5]}")
            reps = fetch_accession_reports(cl, accs, all_versions=True)
            got = {r.get("accession") for r in reps}
            # unversioned input: the API answers with versioned accessions
            got_base = {dlcore.split_acc(x)[1] for x in got}
            not_found = [x for x in accs if x not in got and not (dlcore.split_acc(x)[2] is None
                                                                  and dlcore.split_acc(x)[1] in got_base)]
            twins = []
            if a.input_kind == "inventory":
                # an inventory may list only the GCA of a GCA/GCF pair; fetch the twin so prefer-refseq can act
                cand = {(row.get("Assembly Paired Assembly Accession") or "").strip() for row in inv.values()}
                cand |= {(r.get("paired_accession") or "").strip() for r in reps if r.get("accession") in inv}
                cand = sorted(x for x in cand if dlcore.ACC_RE.match(x) and dlcore.split_acc(x)[2] is not None
                              and x not in got)
                if cand:
                    extra = fetch_accession_reports(cl, cand, all_versions=True)
                    twins = [x for x in cand if x in {r.get("accession") for r in extra}]
                    reps += [r for r in extra if r.get("accession") in twins]
                    got |= set(twins)
                    missing = [x for x in cand if x not in twins]
                    log(f"inventory: {len(twins)} paired twin(s) added"
                        + (f"; {len(missing)} twin(s) not at NCBI, ignored: {missing[:5]}" if missing else ""))
            if a.input_kind == "inventory" or any(dlcore.split_acc(x)[2] is None for x in accs):
                # inventory and unversioned accessions mean "this assembly": drop versions not asked for
                want = set(accs) | set(twins)
                reps = [r for r in reps if r.get("accession") in want
                        or (dlcore.split_acc(r.get("accession"))[1] in {dlcore.split_acc(x)[1] for x in accs
                                                                        if dlcore.split_acc(x)[2] is None})]
            if not_found:
                log(f"{len(not_found)} accession(s) not found at NCBI: {not_found[:10]}")
        log(f"{len(reps)} assembly report(s)")
        tax = fetch_taxonomy(cl, [str((r.get("organism") or {}).get("tax_id", "")) for r in reps],
                             meta / "taxonomy.json") if reps else {}
    except NcbiError as e:
        log(f"metadata error: {e}")
        return EXIT_METADATA
    except (UsageError, OSError) as e:
        log(f"usage error: {e}")
        return EXIT_USAGE

    recs = [dlcore.make_record(r, tax.get(str((r.get("organism") or {}).get("tax_id", ""))),
                               (inv or {}).get(r.get("accession")) if inv is not None else None) for r in reps]
    if inv is not None:     # GCF twin of an inventory GCA row: give it the same inventory fields
        inv_twin = {(row.get("Assembly Paired Assembly Accession") or "").strip(): row for row in inv.values()}
        inv_twin.pop("", None)
        for r in recs:
            if r["inv"] is None:
                r["inv"] = inv[r["paired"]] if r["paired"] in inv else inv_twin.get(r["accession"])
    dlcore.borrow_pair_busco(recs)
    try:
        sel, dec = dlcore.select(recs, F)
    except UsageError as e:
        log(f"usage error: {e}")
        return EXIT_USAGE
    log(f"selected {len(sel)} of {len(recs)} (species: {len({r['species'] for r in sel})})")

    # ---- tables
    rcols = ["accession", "paired", "organism", "species", "genus", "tax_id", "status", "decision", "stage",
             "reasons", "notes", "rank_in_species", "rank_key", "level", "refseq_category", "length", "contig_n50",
             "busco", "busco_from", "checkm_completeness", "annotated", "taxonomy_source"]
    rrows = []
    for r in recs:
        dd = dec[r["accession"]]
        rrows.append({**{k: r[k] for k in ("accession", "paired", "organism", "species", "genus", "tax_id", "status",
                                           "level", "refseq_category", "busco_from", "taxonomy_source")},
                      "length": "" if r["length"] is None else int(r["length"]),
                      "contig_n50": "" if r["contig_n50"] is None else int(r["contig_n50"]),
                      "busco": "" if r["busco"] is None else r["busco"],
                      "checkm_completeness": "" if r["checkm_completeness"] is None else r["checkm_completeness"],
                      "annotated": "yes" if r["annotated"] else "no",
                      "decision": dd["decision"], "stage": dd["stage"], "reasons": ";".join(dd["reasons"]),
                      "notes": ";".join(dd["notes"]), "rank_in_species": dd["rank"], "rank_key": dlcore.rank_text(r)})
    for x in not_found:
        rrows.append({"accession": x, "decision": "not_found", "stage": "metadata",
                      "reasons": "NCBI Datasets returned no report"})
    write_tsv(out / "filter_reasons.tsv", rcols, rrows)
    write_tsv(out / "selection.tsv", ["accession", "organism", "species", "rank_in_species", "level", "release_date"],
              [{"accession": r["accession"], "organism": r["organism"], "species": r["species"],
                "rank_in_species": dec[r["accession"]]["rank"], "level": r["level"], "release_date": r["release_date"]}
               for r in sel])
    acols = core.NCBI_COLS + ["species", "genus", "source", "assembly_status", "current_accession",
                              "assembly_type", "refseq_category", "atypical_warnings", "mag", "rank_in_species"]
    write_tsv(out / "assemblies_selected.tsv", acols,
              [{**r["row"], "species": r["species"], "genus": r["genus"], "source": r["source"],
                "assembly_status": r["status"], "current_accession": r["current_accession"],
                "assembly_type": r["assembly_type"], "refseq_category": r["refseq_category"],
                "atypical_warnings": "|".join(r["atypical_warnings"]), "mag": "yes" if r["mag"] else "",
                "rank_in_species": dec[r["accession"]]["rank"]} for r in sel])

    # ---- incremental plan
    m = load_manifest(out / "manifest.json")
    todo, plan_rows = dlcore.plan_update(sel, m["entries"], a.formats, file_ok_fn(out, a.verify_existing))
    pool_accs = {r["accession"] for r in recs}
    absent = [e["accession"] for e in m["entries"].values()
              if e.get("accession") and e["accession"] not in pool_accs and e.get("status") != "superseded"]
    lookup = {}
    if absent:
        try:
            got = {r["accession"]: dlcore.make_record(r) for r in fetch_accession_reports(cl, absent)}
            lookup = {x: got.get(x) for x in absent}
        except NcbiError as e:
            log(f"could not look up {len(absent)} manifest accession(s): {e}")
    gone = dlcore.classify_gone(m["entries"], sel, recs, lookup)
    for g in gone:
        e = m["entries"].get(g["accession"])
        if e is not None and g["action"] != "superseded":
            e["ncbi_check"] = f"{g['action']} ({now()[:10]}): {g['detail']}"
    if not a.dry_run:
        save_manifest(m, out)
    counts = {}
    for row in plan_rows + gone:
        counts[row["action"]] = counts.get(row["action"], 0) + 1
    log("plan: " + ", ".join(f"{k} {v}" for k, v in sorted(counts.items())) if counts else "plan: nothing")
    summary.update(n_records=len(recs), n_selected=len(sel), not_found=not_found, plan=counts)

    results = []
    if not a.dry_run and todo:
        work.mkdir(parents=True, exist_ok=True)
        log(f"downloading {len(todo)} assembl{'y' if len(todo) == 1 else 'ies'} with engine {a.engine}"
            + (" (dehydrated)" if a.dehydrated else "") + f", {a.threads} thread(s), direct={not a.allow_proxy}")
        try:
            if a.dehydrated:
                results = do_dehydrated(a, opener, todo, m, out, work)
            else:
                with ThreadPoolExecutor(a.threads) as ex:
                    futs = [ex.submit(do_one, a, opener, r, act, m, out, work) for r, act in todo]
                    for fu in as_completed(futs):
                        acc, st, msg = fu.result()
                        log(f"  {acc}: {st} ({msg[:200]})")
                        results.append((acc, st, msg))
        except UsageError as e:
            log(f"usage error: {e}")
            return EXIT_USAGE
    mito_failed = []
    if a.mito and not a.dry_run:     # planned on its own: a mitogenome asked for later is fetched too
        done = [r for r in sel if (m["entries"].get(r["accession"]) or {}).get("status") == "complete"]
        rows, mito_failed = fetch_mito(cl, a, done, out, m, file_ok_fn(out, a.verify_existing))
        log(f"mito: {sum(x[2].endswith(' present') for x in rows)} present, "
            f"{sum(' ok (' in x[2] for x in rows)} fetched, {len(mito_failed)} failed")
        summary["mito_failed"] = mito_failed
    elif a.mito:
        log(f"mito (dry-run): would check {len(a.mito)} kind(s) for {len(sel)} selected assembl"
            f"{'y' if len(sel) == 1 else 'ies'}")
    if not a.dry_run and supersede_older(m, sel, out, a):
        save_manifest(m, out)
    res = {acc: (st, msg) for acc, st, msg in results}
    rep_rows = []
    for row in plan_rows + gone:
        st = res.get(row["accession"])
        rep_rows.append({**row, "result": ("planned (dry-run)" if a.dry_run and row["action"] in
                                           ("new", "updated", "incomplete") else st[0] + ": " + st[1] if st else "")})
    write_tsv(out / "update_report.tsv", ["accession", "action", "previous", "detail", "result"], rep_rows)
    failed = [x for x in results if x[1] != "ok"]
    summary.update(finished=now(), downloaded=len(results) - len(failed), failed=[x[0] for x in failed])
    code = EXIT_FAILED if failed or not_found or mito_failed else EXIT_OK
    summary["exit_code"] = code
    (out / "run_summary.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    log(f"done: {len(results) - len(failed)} ok, {len(failed)} failed, {len(not_found)} not found -> exit {code}; "
        f"see {out}/update_report.tsv")
    return code


if __name__ == "__main__":
    sys.exit(main())
