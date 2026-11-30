"""Regression tests for the 2026-11-30 Codex review of genome_download.py / dlcore.py (findings 1-7) plus
end-to-end coverage (format change, interrupted dehydrated batch, several versions, GCA-only inventory) and
permutation tests of ranking / caps. Offline: packages are built locally from the fixture reports."""
import copy
import hashlib
import json
import random
import sys
import urllib.parse
import zipfile
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import dlcore  # noqa: E402
import genome_download as gd  # noqa: E402
from dlcore import Filters  # noqa: E402

REPORTS = json.loads((HERE / "fixtures" / "annelida_reports_20261130.json").read_text())
TAX = json.loads((HERE / "fixtures" / "annelida_taxonomy_20261130.json").read_text())
REST2FMT = {v: k for k, v in dlcore.REST_TYPES.items()}
BODY = {"genome": ("{a}_V_genomic.fna", b">s\nACGT\n"), "gff3": ("genomic.gff", b"##gff-version 3\n"),
        "protein": ("protein.faa", b">p\nMK\n"), "gbff": ("genomic.gbff", b"LOCUS x\n")}


def rep(acc):
    return copy.deepcopy(next(r for r in REPORTS if r["accession"] == acc))


def make_pkg(path, accs, formats, dehydrated=False):
    """A datasets-like package for several accessions with only the requested formats."""
    files = {"ncbi_dataset/data/assembly_data_report.jsonl":
             b"".join(json.dumps({"accession": a}).encode() + b"\n" for a in accs)}
    for a in accs:
        for f in formats:
            if f in BODY:
                n, b = BODY[f]
                files[f"ncbi_dataset/data/{a}/{n.format(a=a)}"] = b
    md5 = "".join(f"{hashlib.md5(b).hexdigest()}  {n}\n" for n, b in files.items())
    with zipfile.ZipFile(path, "w") as z:
        for n, b in files.items():
            z.writestr(n, b)
        z.writestr("md5sum.txt", md5)
        if dehydrated:
            z.writestr("ncbi_dataset/fetch.txt", "")


@pytest.fixture
def offline(monkeypatch):
    state = {"reports": [], "downloads": [], "mito": [], "mito_fail": False}

    def reports(cl, accs, all_versions=True):
        return [copy.deepcopy(r) for r in state["reports"] if r["accession"] in accs]
    monkeypatch.setattr(gd, "fetch_accession_reports", reports)
    monkeypatch.setattr(gd, "fetch_taxonomy", lambda cl, taxids, f: TAX)

    def fake_download(opener, url, dest, api_key, timeout=120):
        u = urllib.parse.urlparse(url)
        accs = urllib.parse.unquote(u.path.split("/genome/accession/")[1].split("/")[0]).split(",")
        q = urllib.parse.parse_qs(u.query)
        fmts = [REST2FMT[t] for t in q.get("include_annotation_type", [])]
        state["downloads"].append((tuple(accs), tuple(fmts)))
        make_pkg(dest, accs, fmts, dehydrated=q.get("hydrated") == ["DATA_REPORT_ONLY"])
    monkeypatch.setattr(gd, "download_url", fake_download)

    class FakeClient:
        def __init__(self, *a, **k):
            pass

        def efetch_ids(self, db, ids, rettype="", retmode="xml"):
            state["mito"].append((ids[0], rettype))
            if state["mito_fail"]:
                raise RuntimeError("efetch down")
            return ">" + ids[0] + "\nACGT\n" if rettype == "fasta" else "LOCUS " + ids[0] + "\n"
    monkeypatch.setattr(gd, "Client", FakeClient)
    return state


def manifest(out):
    return json.loads((out / "manifest.json").read_text())


def entry(out, acc):
    return manifest(out)["entries"][acc]


A, B = "GCA_978021825.2", "GCA_034190875.2"
COMMON = ["--retry-wait", "0", "--retries", "1"]


# ---------------------------------------------------------------- finding 1 / item 8: interrupted dehydrated batch
def test_dehydrated_cached_batch_not_reused_for_other_accessions(offline, monkeypatch, tmp_path):
    out = tmp_path / "o"
    offline["reports"] = [rep(A), rep(B)]
    real = gd.rehydrate
    monkeypatch.setattr(gd, "rehydrate", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("network down")))
    assert gd.main(["--accessions", A, "-o", str(out), "--dehydrated"] + COMMON) == 1   # interrupted
    monkeypatch.setattr(gd, "rehydrate", real)
    assert gd.main(["--accessions", f"{A},{B}", "-o", str(out), "--dehydrated"] + COMMON) == 0
    e = entry(out, B)
    assert e["status"] == "complete" and {f["format"] for f in e["files"]} >= {"genome", "gff3", "summary"}
    assert (out / f"{B}_genomic.fna").exists()


def test_collect_refuses_package_without_the_accession(tmp_path):
    z = tmp_path / "p.zip"
    make_pkg(z, [A], ["genome"])

    class Args:
        formats, layout, rename, gzip = ["genome", "summary"], "flat", "accession", False
    with pytest.raises(RuntimeError, match="not in package"):
        gd.collect(gd.ZipSource(z), {"accession": B, "species": "T t", "organism": "T t"}, Args, tmp_path / "o")


# ---------------------------------------------------------------- finding 2 / item 8: format change
def test_format_expansion_refetches_cached_package(offline, tmp_path):
    out = tmp_path / "o"
    offline["reports"] = [rep(A)]
    assert gd.main(["--accessions", A, "-o", str(out), "--include", "genome", "--keep-work"] + COMMON) == 0
    assert gd.main(["--accessions", A, "-o", str(out), "--include", "genome,protein", "--keep-work"] + COMMON) == 0
    assert len(offline["downloads"]) == 2 and "protein" in offline["downloads"][1][1]
    e = entry(out, A)
    assert "protein" not in e["formats_absent"] and (out / f"{A}_protein.faa").exists()


# ---------------------------------------------------------------- finding 3 / item 8: several versions
def test_two_selected_versions_tracked_separately_and_forward_supersede(offline, tmp_path):
    out = tmp_path / "o"
    v1 = rep(B)
    v1["accession"] = "GCA_034190875.1"
    offline["reports"] = [v1, rep(B)]
    args = ["--accessions", f"GCA_034190875.1,{B}", "-o", str(out), "--threads", "1"] + COMMON
    assert gd.main(args) == 0
    m = manifest(out)
    assert m["entries"]["GCA_034190875.1"]["status"] == "complete"
    assert m["entries"][B]["status"] == "complete"
    assert m["current"]["GCA_034190875"] == B
    n = len(offline["downloads"])
    assert gd.main(args) == 0 and len(offline["downloads"]) == n            # both unchanged, no flip-flop
    assert (out / "update_report.tsv").read_text().count("\tunchanged\t") == 2
    # selecting only the old version again never marks the newer one superseded
    assert gd.main(["--accessions", "GCA_034190875.1", "-o", str(out)] + COMMON) == 0
    m = manifest(out)
    assert m["entries"][B]["status"] == "complete" and m["current"]["GCA_034190875"] == B
    # selecting only the newer version supersedes the older one
    assert gd.main(["--accessions", B, "-o", str(out)] + COMMON) == 0
    m = manifest(out)
    assert m["entries"]["GCA_034190875.1"]["status"] == "superseded"
    assert m["entries"]["GCA_034190875.1"]["superseded_by"] == B


def test_schema1_manifest_is_migrated(offline, tmp_path):
    out = tmp_path / "o"
    out.mkdir()
    old = {"schema": 1, "entries": {"GCA_978021825": {"accession": A, "version": 2, "status": "complete",
                                                       "files": [], "formats_absent": []}},
           "history": [{"accession": "GCA_978021825.1", "version": 1, "status": "superseded", "files": []}]}
    (out / "manifest.json").write_text(json.dumps(old))
    m = gd.load_manifest(out / "manifest.json")
    assert m["schema"] == 2 and set(m["entries"]) == {A, "GCA_978021825.1"}
    assert m["entries"][A]["base"] == "GCA_978021825" and m["entries"]["GCA_978021825.1"]["status"] == "superseded"


# ---------------------------------------------------------------- finding 4 / item 8: GCA-only inventory
def write_inventory(path, rows):
    cols = ["Assembly Accession", "Assembly Paired Assembly Accession", "Organism Name", "mito_accession",
            "mito_source_derived", "data_types_derived"]
    lines = ["\t".join(cols)] + ["\t".join(r.get(c, "") for c in cols) for r in rows]
    path.write_text("\n".join(lines) + "\n")


def test_inventory_gca_rows_bring_their_refseq_twin(offline, tmp_path):
    inv = tmp_path / "x_assemblies.tsv"
    write_inventory(inv, [{"Assembly Accession": "GCA_000326865.1",
                           "Assembly Paired Assembly Accession": "GCF_000326865.2"}])
    offline["reports"] = [rep("GCA_000326865.1"), rep("GCF_000326865.2"), rep("GCF_000326865.1")]
    out = tmp_path / "o"
    assert gd.main(["--inventory", str(inv), "-o", str(out), "--dry-run"]) == 0
    sel = (out / "selection.tsv").read_text()
    assert "GCF_000326865.2" in sel and "GCA_000326865.1\t" not in sel
    reasons = (out / "filter_reasons.tsv").read_text()
    assert "pair:refseq_preferred(GCF_000326865.2)" in reasons
    assert gd.main(["--inventory", str(inv), "-o", str(tmp_path / "r"), "--dry-run", "--source", "refseq"]) == 0
    assert "GCF_000326865.2" in (tmp_path / "r" / "selection.tsv").read_text()


# ---------------------------------------------------------------- finding 5: asymmetric pair links
def _recs(reports):
    out = [dlcore.make_record(r, TAX.get(str(r["organism"]["tax_id"]))) for r in reports]
    dlcore.borrow_pair_busco(out)
    return out


def test_exclusion_follows_incoming_pair_link():
    # real fixture: GCF_000326865.1 (previous) -> GCA_000326865.1, but GCA_000326865.1 -> GCF_000326865.2
    rs = _recs([rep("GCA_000326865.1"), rep("GCF_000326865.2"), rep("GCF_000326865.1")])
    sel, dec = dlcore.select(rs, Filters(source="all", versions="all", exclude_accessions=["GCF_000326865.1"]))
    assert "GCA_000326865.1" not in {r["accession"] for r in sel}
    assert dec["GCA_000326865.1"]["stage"] == "exclude"
    assert "GCF_000326865.2" in {r["accession"] for r in sel}       # not a twin of GCF_000326865.1


def test_prefer_refseq_follows_incoming_pair_link():
    gca, gcf = rep("GCA_000326865.1"), rep("GCF_000326865.2")
    gca["paired_accession"] = ""                                    # only the GCF names its twin
    sel, dec = dlcore.select(_recs([gca, gcf]), Filters(source="prefer-refseq"))
    assert [r["accession"] for r in sel] == ["GCF_000326865.2"]
    assert dec["GCA_000326865.1"]["stage"] == "pair"
    sel, _ = dlcore.select(_recs([gca, gcf]), Filters(source="prefer-genbank"))
    assert [r["accession"] for r in sel] == ["GCA_000326865.1"]


# ---------------------------------------------------------------- finding 6: --mito planned on its own
def test_mito_added_later_is_fetched_and_failures_count(offline, tmp_path):
    inv = tmp_path / "x_assemblies.tsv"
    write_inventory(inv, [{"Assembly Accession": A, "mito_accession": "OQ000001.1",
                           "mito_source_derived": "same sample (BioSample)"}])
    offline["reports"] = [rep(A)]
    out = tmp_path / "o"
    assert gd.main(["--inventory", str(inv), "-o", str(out)] + COMMON) == 0
    assert gd.main(["--inventory", str(inv), "-o", str(out), "--mito", "fasta"] + COMMON) == 0
    assert offline["mito"] == [("OQ000001.1", "fasta")]
    assert any(f["format"] == "mito-fasta" for f in entry(out, A)["files"])
    assert gd.main(["--inventory", str(inv), "-o", str(out), "--mito", "fasta"] + COMMON) == 0
    assert len(offline["mito"]) == 1                                   # present: not fetched again
    offline["mito_fail"] = True
    assert gd.main(["--inventory", str(inv), "-o", str(out), "--mito", "fasta,gb"] + COMMON) == 1
    s = json.loads((out / "run_summary.json").read_text())
    assert s["mito_failed"] == [A + ":gb"]


# ---------------------------------------------------------------- finding 7: summary md5
@pytest.mark.parametrize("gz", [False, True])
def test_split_summary_md5_matches_written_file(offline, tmp_path, gz):
    out = tmp_path / "o"
    offline["reports"] = [rep(A), rep(B)]
    args = ["--accessions", f"{A},{B}", "-o", str(out), "--dehydrated"] + COMMON + (["--gzip"] if gz else [])
    assert gd.main(args) == 0
    for acc in (A, B):
        f = next(f for f in entry(out, acc)["files"] if f["format"] == "summary")
        assert f["md5"] == gd.md5_file(out / f["path"]) and f["ncbi_md5"] != f["md5"]
    n = len(offline["downloads"])
    assert gd.main(args + ["--verify-existing"]) == 0 and len(offline["downloads"]) == n


# ---------------------------------------------------------------- item 9: permutation invariance
def _degraded_records():
    rs = _recs(REPORTS)
    rnd = random.Random(7)
    for r in rs:                                   # knock out N50 / BUSCO on a third of the records
        if rnd.random() < 0.33:
            r["contig_n50"] = r["scaffold_n50"] = None
            r["row"] = dict(r["row"], contig_N50_kb="")
        if rnd.random() < 0.33:
            r["busco"], r["busco_from"] = None, ""
    return rs


@pytest.mark.parametrize("F", [
    dict(source="prefer-refseq", max_per_species=1),
    dict(source="all", versions="all", max_per_species=2, max_per_genus=3),
    dict(source="prefer-genbank", max_per_genus=1),
    dict(source="all", min_busco=0.5, if_missing="keep", max_per_species=1, max_per_genus=2),
])
def test_selection_independent_of_input_order(F):
    base = _degraded_records()
    sel0, dec0 = dlcore.select(copy.deepcopy(base), Filters(**F))
    ref = ([r["accession"] for r in sel0], dec0)
    for seed in range(8):
        rs = copy.deepcopy(base)
        random.Random(seed).shuffle(rs)
        sel, dec = dlcore.select(rs, Filters(**F))
        assert ([r["accession"] for r in sel], dec) == ref
