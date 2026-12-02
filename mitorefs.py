"""Mitogenome modes of genome_inventory.py (standard library only).

mito: one complete mitogenome per species of a taxon (issue #3), with NCBI lineage; --join-sra adds the public
      transcriptomic SRA runs of each species and flags the same individual (A) vs the same species only (B).
refs: close-relative reference mitogenomes for a target taxon (issue #5), nearest rank first
      (species > genus > family > order > class), written as FASTA + GenBank + table for rna2mt seeding.

  python3 genome_inventory.py mito Annelida -o Annelida_mito --join-sra
  python3 genome_inventory.py refs "Perinereis aibuhitensis" -o refs_out -n 3
  python3 genome_inventory.py refs --taxid 123456 -n 5 --exclude-species "Perinereis aibuhitensis"
"""
import argparse
import csv
import datetime
import re
from collections import defaultdict
from pathlib import Path

import core
import genome_inventory as gi
from ncbi import Client, NcbiError, make_transport, resolve_taxid
from xlsx import write_xlsx

log = gi.log
ESEARCH_MAX = 9999            # nuccore history paging is not reliable past 10 000 hits: split the length range
LADDER = ("species", "genus", "family", "order", "class", "phylum")
PCGS = ("cox1", "cox2", "cox3", "nad1", "nad2", "nad3", "nad4", "nad4l", "nad5", "nad6", "cob", "atp6", "atp8")
SRA_COLS = ["Run", "Experiment", "BioProject", "BioSample", "ScientificName", "TaxID", "LibraryStrategy",
            "LibrarySelection", "LibrarySource", "LibraryLayout", "Platform", "Model", "spots", "bases", "avgLength"]


# ---------------------------------------------------------------- NCBI queries

def mito_term(taxid, min_len=10000, max_len=60000, complete_only=True):
    """nuccore query of (near-)complete mitogenomes under a taxid (issue #3)."""
    t = (f"txid{taxid}[Organism:exp] AND mitochondrion[filter] AND biomol_genomic[PROP] "
         f"AND {min_len}:{max_len}[SLEN]")
    return t + ' AND ("complete genome"[Title] OR srcdb_refseq[PROP])' if complete_only else t


def fetch_mito_docsums(cl, taxid, min_len=10000, max_len=60000, complete_only=True):
    """esummary of every matching record; a query with more than ESEARCH_MAX hits is split by sequence length."""
    out = {}

    def rng(lo, hi):
        h = cl.esearch("nuccore", mito_term(taxid, lo, hi, complete_only))
        if h["count"] > ESEARCH_MAX and hi > lo:
            mid = (lo + hi) // 2
            rng(lo, mid)
            rng(mid + 1, hi)
            return
        if h["count"]:
            log(f"  nuccore txid{taxid} {lo}-{hi} bp: {h['count']} records")
        for j in cl.esummary_history("nuccore", h):
            for m in core.mito_docsums(j):
                out[m["accession"]] = m
    rng(min_len, max_len)
    return [m for m in out.values() if not m["title"].upper().startswith("UNVERIFIED")]


def resolve_all_names(cl, name):
    """Taxon name or synonym -> [taxid] (NCBI Taxonomy, all names); digits returned as-is."""
    name = name.strip()
    if name.isdigit():
        return [name]
    r = cl.esearch("taxonomy", f'"{name}"[All Names]', retmax=20)
    if not r["ids"]:
        raise NcbiError(f"NCBI Taxonomy has no name {name!r}")
    return r["ids"]


# ---------------------------------------------------------------- pure helpers

def is_refseq(m):
    return str(m.get("accession", "")).startswith("NC_") or m.get("source_db", "").lower() == "refseq"


def is_complete(m):
    return m.get("completeness") == "complete" or "complete genome" in m.get("title", "").lower()


def list_key(m):
    """One record per species in mode mito (issue #3): RefSeq NC_ first, then circular, then longest."""
    return (is_refseq(m), m.get("topology") == "circular", core.num(m.get("length")), m.get("accession", ""))


def ref_key(m):
    """Reference order within a rank (issue #5): RefSeq, complete, circular, longer."""
    return (is_refseq(m), is_complete(m), m.get("topology") == "circular", core.num(m.get("length")),
            m.get("accession", ""))


def species_of(m, tax):
    return (tax.get(m["tax_id"]) or {}).get("species") or m.get("organism", "")


def one_per_species(recs, tax, key=list_key):
    """[(best record, all records of that species)], best first by key."""
    g = defaultdict(list)
    for m in recs:
        g[species_of(m, tax)].append(m)
    out = [(max(v, key=key), v) for v in g.values()]
    return sorted(out, key=lambda x: key(x[0]), reverse=True)


def excluded(m, tax, ex_taxids, ex_names, ex_accs):
    if core._base(m["accession"]) in ex_accs:
        return True
    t = m["tax_id"]
    if t in ex_taxids or set((tax.get(t) or {}).get("ancestors", [])) & ex_taxids:
        return True
    names = {m.get("organism", "").lower(), species_of(m, tax).lower()}
    return bool(names & ex_names)


def round_robin_genera(cands, tax):
    """Interleave candidates by genus (best of each genus first) so one genus does not fill every slot."""
    by = defaultdict(list)
    order = []
    for c in cands:
        g = (tax.get(c["tax_id"]) or {}).get("genus") or c.get("organism", "").split(" ")[0]
        if g not in by:
            order.append(g)
        by[g].append(c)
    out = []
    while any(by.values()):
        for g in order:
            if by[g]:
                out.append(by[g].pop(0))
    return out


_ALIAS = {"coi": "cox1", "co1": "cox1", "coxi": "cox1", "cox1": "cox1", "coii": "cox2", "co2": "cox2",
          "coxii": "cox2", "cox2": "cox2", "coiii": "cox3", "co3": "cox3", "coxiii": "cox3", "cox3": "cox3",
          "cob": "cob", "cytb": "cob", "cyb": "cob", "atp6": "atp6", "atpase6": "atp6", "atp8": "atp8",
          "atpase8": "atp8"}
_ROMAN = {"i": "1", "ii": "2", "iii": "3", "1": "1", "2": "2", "3": "3"}


def norm_pcg(gene, product=""):
    """Standard mitochondrial protein-coding gene name from /gene or /product, or '' if not one of the 13."""
    g = re.sub(r"[\s_\-]", "", (gene or "").lower())
    if g in _ALIAS:
        return _ALIAS[g]
    m = re.fullmatch(r"n(?:a)?dh?([1-6]|4l)", g)
    if m:
        return "nad" + m.group(1)
    p = (product or "").lower()
    m = re.search(r"cytochrome c oxidase subunit (iii|ii|i|1|2|3)\b", p)
    if m:
        return "cox" + _ROMAN[m.group(1)]
    if re.search(r"cytochrome b\b", p) or "apocytochrome b" in p:
        return "cob"
    m = re.search(r"nadh dehydrogenase subunit (4l|[1-6])\b", p)
    if m:
        return "nad" + m.group(1)
    m = re.search(r"atp(?:ase| synthase)(?: f0)? subunit ([68])\b", p)
    if m:
        return "atp" + m.group(1)
    return ""


def parse_genbank(text):
    """GenBank flat file(s) -> [{accession, definition, organism, length, seq, pcgs, cds_n, transl_tables, text}]."""
    out = []
    for chunk in re.split(r"^//\s*$", text, flags=re.M):
        if "LOCUS" not in chunk:
            continue
        chunk = chunk[chunk.index("LOCUS"):]
        rec = {"accession": "", "definition": "", "organism": "", "keywords": "", "pcgs": set(), "cds_n": 0,
               "transl_tables": set(), "text": chunk.rstrip() + "\n//\n"}
        lines = chunk.splitlines()
        feats, cur, last_q, seq, section = [], None, None, [], ""
        for ln in lines:
            if ln[:1] != " " and ln.strip():
                section = ln.split()[0]
                if section == "VERSION":
                    rec["accession"] = ln.split()[1]
                elif section == "DEFINITION":
                    rec["definition"] = ln[12:].strip()
                elif section == "KEYWORDS":
                    rec["keywords"] = ln[12:].strip()
                continue
            if section == "DEFINITION":
                rec["definition"] += " " + ln.strip()
            elif section == "SOURCE" and ln.startswith("  ORGANISM"):
                rec["organism"] = ln[12:].strip()
            elif section == "FEATURES":
                if len(ln) > 5 and ln[5] != " " and ln[:5] == "     ":
                    cur = {"key": ln[5:21].strip(), "q": {}}
                    feats.append(cur)
                    last_q = None
                elif cur is not None and ln[21:22] == "/":
                    k, _, v = ln[22:].partition("=")
                    last_q = k
                    cur["q"][k] = v.strip('"')
                elif cur is not None and last_q:
                    cur["q"][last_q] = (cur["q"][last_q] + " " + ln.strip()).strip('"')
            elif section == "ORIGIN":
                seq.append(re.sub(r"[^A-Za-z]", "", ln))
        for f in feats:
            if f["key"] != "CDS":
                continue
            rec["cds_n"] += 1
            g = norm_pcg(f["q"].get("gene", ""), f["q"].get("product", ""))
            if g:
                rec["pcgs"].add(g)
            if f["q"].get("transl_table"):
                rec["transl_tables"].add(f["q"]["transl_table"])
        rec["seq"] = "".join(seq).upper()
        rec["length"] = len(rec["seq"])
        out.append(rec)
    return out


def fasta(acc, desc, seq, width=70):
    return f">{acc} {desc}\n" + "".join(seq[i:i + width] + "\n" for i in range(0, len(seq), width))


# ---------------------------------------------------------------- shared plumbing

def common_args(p):
    p.add_argument("--taxid", help="NCBI taxid (instead of / to disambiguate the name)")
    p.add_argument("-o", "--out", help="output directory")
    p.add_argument("--refresh", action="store_true", help="ignore cached raw responses")
    p.add_argument("--email", help="NCBI e-mail (else $NCBI_EMAIL)")
    p.add_argument("--api-key", help="NCBI API key (else $NCBI_API_KEY)")
    p.add_argument("--ncbi-proxy", choices=["auto", "direct", "env"], default="direct",
                   help="direct (default), auto (direct then environment proxy), env")


def taxonomy(cl, cache, taxids):
    return cache.get_incremental("taxonomy", set(taxids) - {""}, lambda xs: gi.fetch_taxonomy(cl, xs),
                                 lambda a, b: {**a, **b})


def write_tsv(path, cols, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows({k: core.tsv_safe(v) for k, v in r.items()} for r in rows)


# ---------------------------------------------------------------- mode: mito

def sra_join(chosen, groups, runs, tax, graph, attrs):
    """Per (species mitogenome, transcriptomic run) rows. pair = A same individual (run BioSample = a mitogenome
    BioSample of the species, or linked by ENA sample relation / same ToLID), else B same species."""
    runs_by_sp = defaultdict(list)
    for r in runs:
        t = core.norm_taxid(r.get("TaxID"))
        sp = (tax.get(t) or {}).get("species") or r.get("ScientificName", "")
        runs_by_sp[sp].append(r)
    rows = []
    for m in chosen:
        sp = species_of(m, tax)
        for r in runs_by_sp.get(sp, []):
            hit, ev = m, "unknown"
            for cand in sorted(groups[sp], key=lambda x: x is not m):
                e = core.specimen_evidence(r.get("BioSample", ""), cand.get("biosample", ""), graph, attrs)
                if e.startswith("same"):
                    hit, ev = cand, e
                    break
                if e.startswith("different") and cand is m:
                    ev = e
            rows.append({"species": sp, "pair": "A same individual" if ev.startswith("same") else "B same species",
                         "specimen_evidence": ev, "mito_accession": hit["accession"],
                         "mito_biosample": hit.get("biosample", ""), "Gb": round(core.num(r.get("bases")) / 1e9, 3),
                         **{k: r.get(k, "") for k in SRA_COLS}})
    return sorted(rows, key=lambda x: (x["species"], x["pair"], -core.num(x["spots"])))


def main_mito(argv):
    p = argparse.ArgumentParser(prog="genome_inventory.py mito",
                                description="One complete mitogenome per species of a taxon (issue #3).")
    p.add_argument("taxon", nargs="?", help="taxon name or NCBI taxid")
    common_args(p)
    p.add_argument("--min-len", type=int, default=10000, help="minimum length in bp (default 10000)")
    p.add_argument("--max-len", type=int, default=60000, help="maximum length in bp (default 60000)")
    p.add_argument("--any-title", action="store_true",
                   help='keep INSDC records without "complete genome" in the title (default: complete or RefSeq only)')
    p.add_argument("--join-sra", action="store_true",
                   help="add transcriptomic SRA runs of each species; pair A = same individual, B = same species")
    p.add_argument("--sra-batch", type=int, default=gi.SRA_BATCH, metavar="N", help="taxa per SRA query")
    a = p.parse_args(argv)
    if not (a.taxon or a.taxid):
        p.error("give a taxon or --taxid")
    name = (a.taxon or a.taxid).strip().replace(" ", "_")
    out = Path(a.out or f"{name}_mitogenomes")
    cache = gi.Cache(out / "raw", a.refresh)
    cl = Client(a.email, a.api_key, transport=make_transport(a.ncbi_proxy, log))
    try:
        taxid = a.taxid or cache.get("taxid", lambda: resolve_taxid(cl, a.taxon))
        log(f"{a.taxon or ''} -> taxid {taxid}")
        recs = cache.get(f"mito_{taxid}_{a.min_len}_{a.max_len}_{'any' if a.any_title else 'complete'}",
                         lambda: fetch_mito_docsums(cl, taxid, a.min_len, a.max_len, not a.any_title))
        log(f"{len(recs)} mitogenome records")
        tax = taxonomy(cl, cache, {m["tax_id"] for m in recs})
        picked = one_per_species(recs, tax)
        chosen = [b for b, _ in picked]
        groups = {species_of(b, tax): v for b, v in picked}
        rows = []
        for best, v in picked:
            n = tax.get(best["tax_id"]) or {}
            rows.append({**{k: n.get(k, "") for k in core.RANKS}, "organism": best["organism"],
                         "tax_id": best["tax_id"], "accession": best["accession"],
                         "source": "RefSeq" if is_refseq(best) else "INSDC", "length": best["length"],
                         "topology": best["topology"], "completeness": best["completeness"], "title": best["title"],
                         "biosample": best["biosample"], "create_date": best["create_date"],
                         "records_of_species": len(v),
                         "other_accessions": core.join((m["accession"] for m in sorted(v, key=list_key, reverse=True)
                                                        if m is not best), 20)})
        pairs = []
        if a.join_sra:
            log("transcriptomic SRA runs of these species ...")
            parts = out / "raw" / "sra_rna_parts"
            sra = cache.get_incremental(
                "sra_rna", {m["tax_id"] for m in chosen},
                lambda xs: gi.fetch_sra(cl, xs, a.sra_batch, parts, '"transcriptomic"[Source]', xml=False),
                lambda x, y: {"runinfo": x["runinfo"] + y["runinfo"], "xml": {}})
            runs = list({r["Run"]: r for r in sra["runinfo"]}.values())
            tax.update(taxonomy(cl, cache, {core.norm_taxid(r.get("TaxID")) for r in runs}))
            sp_with = {(tax.get(core.norm_taxid(r.get("TaxID"))) or {}).get("species") for r in runs}
            bs = ({r.get("BioSample", "") for r in runs}
                  | {m.get("biosample", "") for sp, v in groups.items() if sp in sp_with for m in v}) - {""}
            log(f"  {len(runs)} runs; ENA sample relations / ToLID for {len(bs)} BioSamples ...")
            info = cache.get_incremental(
                "sample_info", bs, lambda xs: gi.fetch_sample_info(cl, xs),
                lambda x, y: {"relations": {**x["relations"], **y["relations"]}, "attrs": {**x["attrs"], **y["attrs"]}})
            pairs = sra_join(chosen, groups, runs, tax, core.sample_graph(info["relations"]), info["attrs"])
            cnt = defaultdict(lambda: [0, 0])
            for x in pairs:
                cnt[x["species"]][0] += 1
                cnt[x["species"]][1] += x["pair"].startswith("A")
            for r in rows:
                c = cnt.get(species_of({"tax_id": r["tax_id"], "organism": r["organism"]}, tax), [0, 0])
                r["rna_runs"], r["rna_runs_same_individual"] = c[0] or "", c[1] or ""
    except NcbiError as e:
        log(f"FAILED: {e}\n  rerun the same command to resume from {out / 'raw'}")
        return 1
    cols = list(core.RANKS) + ["organism", "tax_id", "accession", "source", "length", "topology", "completeness",
                               "title", "biosample", "create_date", "records_of_species", "other_accessions"]
    if a.join_sra:
        cols += ["rna_runs", "rna_runs_same_individual"]
    pair_cols = ["species", "pair", "specimen_evidence", "mito_accession", "mito_biosample", "Gb"] + SRA_COLS
    date = f"{datetime.date.today():%Y%m%d}"
    query = [("taxon", a.taxon or ""), ("taxid", taxid), ("date", date),
             ("nuccore query", mito_term(taxid, a.min_len, a.max_len, not a.any_title)),
             ("one per species", "RefSeq NC_ first, then circular, then longest; UNVERIFIED records dropped"),
             ("records", len(recs)), ("species", len(rows))]
    if a.join_sra:
        query += [("SRA query", 'txid<species>[Organism:exp] AND "transcriptomic"[Source]'),
                  ("pair", "A same individual: run BioSample = a mitogenome BioSample of the species, or ENA sample "
                           "relation, or same ToLID; B same species only"),
                  ("species with RNA runs", sum(1 for r in rows if r.get("rna_runs"))),
                  ("species with same-individual RNA", sum(1 for r in rows if r.get("rna_runs_same_individual")))]
    write_tsv(out / f"{name}_mitogenome_list.tsv", cols, rows)
    sheets = {"Mitogenomes": (cols, rows)}
    if a.join_sra:
        write_tsv(out / f"{name}_mito_sra.tsv", pair_cols, pairs)
        sheets["Mito_SRA"] = (pair_cols, pairs)
    sheets["Query"] = (["item", "value"], [list(q) for q in query])
    xlsx = write_xlsx(out / f"{name}_mitogenomes_{date}.xlsx", sheets)
    log("DONE")
    for k, v in query[5:]:
        print(f"  {k}: {v}")
    print(f"  -> {xlsx}")
    return 0


# ---------------------------------------------------------------- mode: refs

def ladder(taxid, node, max_rank):
    """[(taxid, rank, name)] from the target up to max_rank, nearest first."""
    stop = LADDER.index(max_rank)
    steps = [(taxid, node.get("rank_derived", ""), node.get("name", ""))]
    for t, rank, nm in reversed(node.get("lineage_ex", [])):
        if rank in LADDER:
            if LADDER.index(rank) > stop:
                break
            steps.append((t, rank, nm))
    return steps


def fetch_genbank(cl, cache_dir, accs):
    """GenBank flat files by accession, one cached file per record."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    todo = [x for x in accs if not (cache_dir / f"{x}.gb").exists()]
    for b in gi.batches(todo, 20):
        for rec in parse_genbank(cl.efetch_ids("nuccore", b, rettype="gb", retmode="text")):
            (cache_dir / f"{rec['accession']}.gb").write_text(rec["text"], encoding="utf-8")
    out = {}
    for x in accs:
        f = cache_dir / f"{x}.gb"
        if f.exists():
            out[x] = parse_genbank(f.read_text(encoding="utf-8"))[0]
    return out


def main_refs(argv):
    p = argparse.ArgumentParser(prog="genome_inventory.py refs",
                                description="Close-relative reference mitogenomes for a target taxon (issue #5).")
    p.add_argument("taxon", nargs="?", help="target species / genus / family name, or taxid")
    common_args(p)
    p.add_argument("-n", type=int, default=3, help="number of references (default 3)")
    p.add_argument("--min-len", type=int, default=12000, help="minimum length in bp (default 12000)")
    p.add_argument("--max-len", type=int, default=60000, help="maximum length in bp (default 60000)")
    p.add_argument("--complete-only", action="store_true", help='only "complete genome" titles or RefSeq records')
    p.add_argument("--min-pcg", type=int, default=13, help="minimum annotated standard PCGs (default 13)")
    p.add_argument("--max-rank", choices=LADDER[1:], default="class", help="highest rank to fall back to")
    p.add_argument("--no-diverse-genera", dest="diverse_genera", action="store_false",
                   help="within a rank, do not interleave genera (default: best of each genus first)")
    p.add_argument("--exclude-acc", nargs="+", action="extend", default=[], metavar="ACC")
    p.add_argument("--exclude-species", nargs="+", action="extend", default=[], metavar="NAME",
                   help="names (synonyms resolved through NCBI Taxonomy, lower ranks included) to leave out")
    a = p.parse_args(argv)
    if not (a.taxon or a.taxid):
        p.error("give a target taxon or --taxid")
    name = (a.taxon or a.taxid).strip().replace(" ", "_")
    out = Path(a.out or f"refs_{name}")
    cache = gi.Cache(out / "raw", a.refresh)
    cl = Client(a.email, a.api_key, transport=make_transport(a.ncbi_proxy, log))
    chosen, evaluated = [], []
    try:
        taxid = a.taxid or resolve_taxid(cl, a.taxon)
        node = gi.fetch_taxonomy(cl, [taxid]).get(taxid) or {}
        steps = ladder(taxid, node, a.max_rank)
        log(f"{a.taxon or ''} -> taxid {taxid} ({node.get('rank_derived', '?')}); ladder: "
            + " > ".join(f"{r} {n}" for _, r, n in steps))
        ex_taxids = {t for nm in a.exclude_species for t in resolve_all_names(cl, nm)}
        ex_names = {nm.strip().lower() for nm in a.exclude_species}
        ex_accs = {core._base(x) for x in a.exclude_acc}
        seen_acc, seen_sp = set(), set()
        for t, rank, nm in steps:
            if len(chosen) >= a.n:
                break
            recs = cache.get(f"mito_{t}_{a.min_len}_{a.max_len}_{'complete' if a.complete_only else 'any'}",
                             lambda: fetch_mito_docsums(cl, t, a.min_len, a.max_len, a.complete_only))
            recs = [m for m in recs if m["accession"] not in seen_acc]
            seen_acc |= {m["accession"] for m in recs}
            tax = taxonomy(cl, cache, {m["tax_id"] for m in recs})
            keep = [m for m in recs if not excluded(m, tax, ex_taxids, ex_names, ex_accs)]
            log(f"  {rank} {nm}: {len(recs)} new records, {len(recs) - len(keep)} excluded")
            groups = {species_of(b, tax): v for b, v in one_per_species(keep, tax, ref_key)}
            for sp in seen_sp:
                groups.pop(sp, None)
            # every record of a species is a candidate, best first, so a bad annotation falls back to the next one
            order = sorted(groups, key=lambda s: ref_key(max(groups[s], key=ref_key)), reverse=True)
            if a.diverse_genera:
                firsts = round_robin_genera([max(groups[s], key=ref_key) for s in order], tax)
                order = [species_of(m, tax) for m in firsts]
            for sp in order:
                if len(chosen) >= a.n:
                    break
                cands = sorted(groups[sp], key=ref_key, reverse=True)[:5]
                gbs = fetch_genbank(cl, out / "raw" / "gb", [m["accession"] for m in cands])
                for m in cands:
                    g = gbs.get(m["accession"])
                    why = f"rank {rank} ({nm}); {'RefSeq' if is_refseq(m) else 'INSDC'}"
                    if g is None:
                        verdict = "rejected: GenBank record not retrieved"
                    elif "UNVERIFIED" in (g["definition"] + g["keywords"]).upper():
                        verdict = "rejected: UNVERIFIED"
                    elif len(g["pcgs"]) < a.min_pcg:
                        verdict = (f"rejected: {len(g['pcgs'])} standard PCGs < {a.min_pcg} "
                                   f"(missing {','.join(x for x in PCGS if x not in g['pcgs'])})")
                    else:
                        verdict = "chosen"
                    row = {"rank_found": rank, "ladder_taxon": nm, "accession": m["accession"],
                           "organism": m["organism"], "species": sp, "tax_id": m["tax_id"],
                           "genus": (tax.get(m["tax_id"]) or {}).get("genus", ""),
                           "family": (tax.get(m["tax_id"]) or {}).get("family", ""), "length": m["length"],
                           "topology": m["topology"], "completeness": "complete" if is_complete(m) else "",
                           "source": "RefSeq" if is_refseq(m) else "INSDC", "biosample": m["biosample"],
                           "pcg_n": len(g["pcgs"]) if g else "",
                           "pcgs_missing": ",".join(x for x in PCGS if g and x not in g["pcgs"]),
                           "transl_table": ",".join(sorted(g["transl_tables"])) if g else "",
                           "decision": verdict, "why": why, "_gb": g}
                    evaluated.append(row)
                    if verdict == "chosen":
                        chosen.append(row)
                        seen_sp.add(sp)
                        break
    except NcbiError as e:
        log(f"FAILED: {e}\n  rerun the same command to resume from {out / 'raw'}")
        return 1
    if not chosen:
        log("no reference mitogenome passed the filters; try a higher --max-rank, lower --min-len or --min-pcg")
        return 1
    if len(chosen) < a.n:
        log(f"WARNING: only {len(chosen)} of {a.n} references found up to {a.max_rank}")
    if chosen[0]["rank_found"] != steps[0][1]:
        log(f"NOTE: nothing at {steps[0][1]} level; nearest references are at {chosen[0]['rank_found']} level")
    (out / "refs").mkdir(parents=True, exist_ok=True)
    allfa, allgb = [], []
    for r in chosen:
        g = r["_gb"]
        fa = fasta(r["accession"], f"{r['organism']} rank_found={r['rank_found']}", g["seq"])
        (out / "refs" / f"{r['accession']}.fasta").write_text(fa, encoding="utf-8")
        allfa.append(fa)
        allgb.append(g["text"])
    (out / "refs.fasta").write_text("".join(allfa), encoding="utf-8")
    (out / "refs.gb").write_text("".join(allgb), encoding="utf-8")
    cols = ["rank_found", "ladder_taxon", "accession", "organism", "species", "tax_id", "genus", "family", "length",
            "topology", "completeness", "source", "biosample", "pcg_n", "pcgs_missing", "transl_table", "decision",
            "why"]
    write_tsv(out / "refs.tsv", cols, chosen)
    write_tsv(out / "refs_candidates.tsv", cols, evaluated)
    gc, gcn = node.get("mito_gcode", ""), node.get("mito_gcode_name", "")
    tables = {x for r in chosen for x in r["transl_table"].split(",") if x}
    log("DONE")
    for r in chosen:
        print(f"  {r['accession']}  {r['organism']}  rank_found={r['rank_found']}  {r['length']} bp  "
              f"{r['pcg_n']} PCGs")
    print(f"  genetic code (NCBI Taxonomy, mitochondrial) of {a.taxon or taxid}: {gc} {gcn}".rstrip()
          + (f"  -> rna2mt --gcode {gc}" if gc else ""))
    if gc and tables - {gc}:
        print(f"  NOTE: reference CDS use transl_table {','.join(sorted(tables))}")
    print(f"  -> {out / 'refs.fasta'}, {out / 'refs.gb'}, {out / 'refs.tsv'} (all candidates: refs_candidates.tsv)")
    return 0


def main(argv):
    mode, rest = argv[0], argv[1:]
    return main_mito(rest) if mode == "mito" else main_refs(rest)


if __name__ == "__main__":
    import sys
    sys.exit(main(sys.argv[1:]))
