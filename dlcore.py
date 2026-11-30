"""Pure logic of genome_download.py (no network, no file downloads): records, filters, GCA/GCF pairing,
ranking and per-species / per-genus caps, manifest planning, file naming, md5 parsing.

Everything here is deterministic and tested offline (tests/test_download.py). See docs/DOWNLOAD_DESIGN.md.
Standard library only (Python >= 3.8).
"""
import csv
import re

import core

FORMATS = ["genome", "gff3", "gtf", "gbff", "rna", "cds", "protein", "seq-report", "summary"]
# datasets CLI --include names / REST include_annotation_type values; "summary" is the package's own
# assembly_data_report.jsonl (always in the package, md5-listed)
DATASETS_INCLUDE = {"genome": "genome", "gff3": "gff3", "gtf": "gtf", "gbff": "gbff", "rna": "rna",
                    "cds": "cds", "protein": "protein", "seq-report": "seq-report"}
REST_TYPES = {"genome": "GENOME_FASTA", "gff3": "GENOME_GFF", "gtf": "GENOME_GTF", "gbff": "GENOME_GBFF",
              "rna": "RNA_FASTA", "cds": "CDS_FASTA", "protein": "PROT_FASTA", "seq-report": "SEQUENCE_REPORT"}
FORMAT_ALIASES = {"gff": "gff3", "fna": "genome", "fasta": "genome", "faa": "protein", "gbk": "gbff",
                  "genbank": "gbff", "seq_report": "seq-report", "sequence-report": "seq-report",
                  # ncbi-genome-download -F names
                  "protein-fasta": "protein", "cds-fasta": "cds", "rna-fasta": "rna",
                  "assembly-report": "seq-report",
                  # genome_updater -f suffixes (a trailing .gz is dropped first)
                  "genomic.fna": "genome", "genomic.gff": "gff3", "genomic.gbff": "gbff", "genomic.gtf": "gtf",
                  "protein.faa": "protein", "rna_from_genomic.fna": "rna", "rna.fna": "rna",
                  "cds_from_genomic.fna": "cds"}
# collected file suffix per format (accession / species naming)
SUFFIX = {"genome": "_genomic.fna", "gff3": "_genomic.gff3", "gtf": "_genomic.gtf", "gbff": "_genomic.gbff",
          "rna": "_rna.fna", "cds": "_cds_from_genomic.fna", "protein": "_protein.faa",
          "seq-report": "_sequence_report.jsonl", "summary": "_assembly_data_report.jsonl"}
LEVELS = {"complete": "Complete Genome", "complete genome": "Complete Genome", "complete_genome": "Complete Genome", "chromosome": "Chromosome",
          "scaffold": "Scaffold", "contig": "Contig"}
ACC_RE = re.compile(r"^(GC[AF])_(\d{9})(?:\.(\d+))?$")
NUMERIC_FILTERS = ("min_size", "max_size", "max_contigs", "min_contig_n50", "min_scaffold_n50", "min_busco",
                   "min_checkm_completeness", "max_checkm_contamination")


class UsageError(ValueError):
    """Bad option combination or value (exit code 2)."""


# ---------------------------------------------------------------- parsing helpers
def parse_formats(text):
    out = []
    for f in re.split(r"[,\s]+", (text or "").strip().lower()):
        if not f:
            continue
        f = FORMAT_ALIASES.get(f[:-3] if f.endswith(".gz") else f, f)
        if f == "none":
            continue
        if f not in FORMATS:
            raise UsageError(f"unknown format {f!r}; choose from {','.join(FORMATS)}")
        if f not in out:
            out.append(f)
    return out


def parse_size(text):
    """'500k' / '1.5M' / '2G' / '123456' -> int bp (None when empty)."""
    if text in (None, ""):
        return None
    m = re.fullmatch(r"\s*([\d.]+)\s*([kKmMgG]?)[bB]?[pP]?\s*", str(text))
    if not m:
        raise UsageError(f"bad size {text!r} (use e.g. 500k, 1.5M, 2G)")
    return int(float(m.group(1)) * {"": 1, "k": 1e3, "m": 1e6, "g": 1e9}[m.group(2).lower()])


def parse_fraction(text):
    """BUSCO / CheckM thresholds: 90 or 0.9 -> 0.9 (values > 1 are read as percent)."""
    if text in (None, ""):
        return None
    v = float(text)
    return v / 100 if v > 1 else v


def split_acc(acc):
    """'GCA_000001405.29' -> ('GCA', 'GCA_000001405', 29); version None when absent."""
    m = ACC_RE.match(acc or "")
    if not m:
        return None, acc, None
    return m.group(1), f"{m.group(1)}_{m.group(2)}", int(m.group(3)) if m.group(3) else None


def read_list(text_or_file, opener=open):
    """'a,b,c' or '@file' (one item per line, # comments) -> list of stripped items."""
    if not text_or_file:
        return []
    if text_or_file.startswith("@"):
        with opener(text_or_file[1:], encoding="utf-8") as f:
            items = [ln.split("#", 1)[0].strip() for ln in f]
    else:
        items = [x.strip() for x in text_or_file.split(",")]
    return [x for x in items if x]


def read_accession_file(lines):
    """Old ncbi_datasets_v9.3 input: one accession per line (first token); headers / comments / blanks skipped;
    order kept, duplicates removed. Returns (accessions, ignored_lines)."""
    out, seen, bad = [], set(), []
    for ln in lines:
        tok = ln.strip().split("\t")[0].split(",")[0].split()
        if not tok or tok[0].startswith("#"):
            continue
        acc = tok[0].strip().strip("'\"")
        if not ACC_RE.match(acc):
            bad.append(acc)
            continue
        if acc not in seen:
            seen.add(acc)
            out.append(acc)
    return out, bad


def _num_or_none(x):
    if x in (None, ""):
        return None
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


# ---------------------------------------------------------------- records
def make_record(rep, tax=None, inv=None):
    """Datasets v2 genome report (+ NCBI taxonomy entry, + inventory TSV row) -> flat record used by filters.
    Values the report lacks stay None so filters can tell 'missing' from 'zero'."""
    ai, st = rep.get("assembly_info") or {}, rep.get("assembly_stats") or {}
    org = rep.get("organism") or {}
    acc = rep.get("accession", "")
    prefix, base, version = split_acc(acc)
    atyp = ai.get("atypical") or {}
    warnings = [w.lower() for w in (atyp.get("warnings") or [])]
    notes = [n.lower() for n in (ai.get("genome_notes") or [])]
    ann = rep.get("annotation_info") or {}
    busco = (ann.get("busco") or {}).get("complete")
    ck = rep.get("checkm_info") or {}
    name = org.get("organism_name", "")
    tax = tax or {}
    species, genus, tsrc = tax.get("species", ""), tax.get("genus", ""), "ncbi"
    if not species:                              # e.g. taxon above species rank, or taxonomy not fetched
        w = name.split()
        species = " ".join(w[:2]) if len(w) >= 2 else name
        tsrc = "name"
    if not genus:
        genus = species.split()[0] if species else ""
        tsrc = "name" if tsrc == "ncbi" and not tax else tsrc
    length = _num_or_none(st.get("total_sequence_length"))
    return {
        "accession": acc, "base": base, "version": version, "prefix": prefix,
        "source": {"GCF": "RefSeq", "GCA": "GenBank"}.get(prefix, ""),
        "paired": rep.get("paired_accession", "") or "",
        "current_accession": rep.get("current_accession", "") or "",
        "status": ai.get("assembly_status", "") or "",
        "organism": name, "tax_id": str(org.get("tax_id", "")),
        "species": species, "genus": genus, "taxonomy_source": tsrc,
        "ancestors": [str(a) for a in tax.get("ancestors", [])],
        "level": ai.get("assembly_level", "") or "",
        "refseq_category": ai.get("refseq_category", "") or "",
        "assembly_type": ai.get("assembly_type", "") or "",
        "release_date": ai.get("release_date", "") or "",
        "length": length,
        "contigs": _num_or_none(st.get("number_of_contigs")),
        "contig_n50": _num_or_none(st.get("contig_n50")),
        "scaffold_n50": _num_or_none(st.get("scaffold_n50")),
        "busco": _num_or_none(busco), "busco_from": "own" if _num_or_none(busco) is not None else "",
        "checkm_completeness": _num_or_none(ck.get("completeness")),
        "checkm_contamination": _num_or_none(ck.get("contamination")),
        "annotated": bool(ann),
        "atypical": bool(atyp.get("is_atypical")), "atypical_warnings": warnings,
        "mag": any("metagenome" in n for n in notes),
        "contaminated": any("contaminat" in w for w in warnings + notes),
        "mito_only": length is not None and 0 < length < 1e6,
        "ani_status": ((rep.get("average_nucleotide_identity") or {}).get("taxonomy_check_status") or ""),
        "inv": inv,
        "row": core.assembly_row(rep),
    }


def borrow_pair_busco(records):
    """BUSCO is computed on the RefSeq annotation; the GenBank twin of the same assembly gets the GCF value
    (marked busco_from=pair:<acc>) so a BUSCO filter treats both members of a pair alike."""
    by_acc = {r["accession"]: r for r in records}
    for r in records:
        if r["busco"] is None and r["paired"] in by_acc and by_acc[r["paired"]]["busco_from"] == "own":
            r["busco"] = by_acc[r["paired"]]["busco"]
            r["busco_from"] = "pair:" + r["paired"]


def read_inventory(path, opener=open):
    """<taxon>_assemblies.tsv from genome_inventory.py -> {accession: row}; the "'" that tsv_safe adds in front
    of = + - @ is removed again."""
    with opener(path, encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if rows and "Assembly Accession" not in rows[0]:
        raise UsageError(f"{path}: no 'Assembly Accession' column; is this a genome_inventory *_assemblies.tsv?")
    clean = lambda v: v[1:] if isinstance(v, str) and len(v) > 1 and v[0] == "'" and v[1] in "=+-@" else v
    return {r["Assembly Accession"]: {k: clean(v) for k, v in r.items()} for r in rows if r.get("Assembly Accession")}


# ---------------------------------------------------------------- filters
def _name_match(rec, names, fuzzy):
    hay = [rec["organism"].lower(), rec["species"].lower()]
    for n in names:
        n = n.lower()
        for h in hay:
            if h == n or h.startswith(n + " ") or (fuzzy and n in h):
                return n
    return None


def _genus_match(rec, genera, fuzzy):
    g = (rec["genus"] or "").lower()
    return any(g == x.lower() or (fuzzy and x.lower() in g) for x in genera) if g else False


def _taxid_match(rec, taxids):
    ids = {rec["tax_id"]} | set(rec["ancestors"])
    hit = ids & set(taxids)
    return sorted(hit)[0] if hit else None


WHERE_RE = re.compile(r"^(.+?)(>=|<=|!=|=|~|>|<)(.*)$")


def parse_where(exprs):
    out = []
    for e in exprs or []:
        m = WHERE_RE.match(e)
        if not m or not m.group(1).strip():
            raise UsageError(f"bad --where {e!r}; use COL=V, COL!=V, COL~REGEX, COL>=N, COL<=N, COL>N, COL<N")
        col, op, val = m.group(1).strip(), m.group(2), m.group(3).strip()
        if op in (">=", "<=", ">", "<"):
            try:
                val = float(val)
            except ValueError:
                raise UsageError(f"--where {e!r}: {op} needs a number")
        if op == "~":
            try:
                val = re.compile(val, re.I)
            except re.error as x:
                raise UsageError(f"--where {e!r}: bad regex ({x})")
        out.append((col, op, val, e))
    return out


def _where_ok(cell, op, val):
    """None = missing value (numeric test on empty / non-numeric cell)."""
    if op == "=":
        return cell == val
    if op == "!=":
        return cell != val
    if op == "~":
        return bool(val.search(cell or ""))
    x = _num_or_none(cell)
    if x is None:
        return None
    return {">=": x >= val, "<=": x <= val, ">": x > val, "<": x < val}[op]


class Filters:
    """All selection options in one place (built from argparse in genome_download.py, or directly in tests).
    Unset options do nothing."""
    def __init__(self, **kw):
        d = dict(source="prefer-refseq", versions="latest", levels=None, refseq_category=None,
                 exclude_atypical=False, exclude_mag=False, exclude_contaminated=False, exclude_alternate=False,
                 exclude_mito_only=False, exclude_ani_failed=False, released_after=None, released_before=None,
                 min_size=None, max_size=None, max_contigs=None, min_contig_n50=None, min_scaffold_n50=None,
                 min_busco=None, min_checkm_completeness=None, max_checkm_contamination=None,
                 annotated="any", species=(), exclude_species=(), genus=(), fuzzy_names=False, taxids=(),
                 exclude_taxids=(), exclude_accessions=(), if_missing="drop", require_data=(),
                 same_sample_mito=False, where=(), max_per_species=None, max_per_genus=None)
        bad = set(kw) - set(d)
        if bad:
            raise TypeError(f"unknown filter option(s): {sorted(bad)}")
        d.update({k: v for k, v in kw.items() if v is not None})
        if d["source"] not in ("refseq", "genbank", "all", "prefer-refseq", "prefer-genbank"):
            raise UsageError(f"--source {d['source']!r}")
        if d["versions"] not in ("latest", "all"):
            raise UsageError(f"--versions {d['versions']!r}")
        if d["if_missing"] not in ("drop", "keep"):
            raise UsageError(f"--if-missing {d['if_missing']!r}")
        if d["annotated"] not in ("any", "yes", "no"):
            raise UsageError(f"--annotated {d['annotated']!r}")
        if d["levels"] and {x.strip().lower() for x in d["levels"]} == {"all"}:
            d["levels"] = None          # genome_updater / ngd spelling for "any level"
        if d["levels"]:
            lv = set()
            for x in d["levels"]:
                k = x.strip().lower()
                if k not in LEVELS:
                    raise UsageError(f"assembly level {x!r}; choose from complete,chromosome,scaffold,contig")
                lv.add(LEVELS[k])
            d["levels"] = lv
        if d["refseq_category"]:
            ok = {"reference", "reference genome", "na", "none"}
            for x in d["refseq_category"]:
                if x.lower() not in ok:
                    raise UsageError(f"--refseq-category {x!r}; choose from reference,na")
        for k in ("max_per_species", "max_per_genus"):
            if d[k] is not None and int(d[k]) < 1:
                raise UsageError(f"--{k.replace('_', '-')} must be >= 1")
        d["where"] = parse_where(d["where"]) if d["where"] and isinstance(d["where"][0], str) else list(d["where"])
        self.__dict__.update(d)

    def needs_inventory(self):
        return bool(self.require_data or self.same_sample_mito or self.where)


def record_reasons(r, F):
    """Per-record filters. Returns (reasons, notes): every failing test is listed (not only the first), so the
    reasons table explains each record completely. notes record values kept despite being missing."""
    reasons, notes = [], []
    if F.source == "refseq" and r["prefix"] != "GCF":
        reasons.append("source:not_refseq")
    if F.source == "genbank" and r["prefix"] != "GCA":
        reasons.append("source:not_genbank")
    if F.versions == "latest" and r["status"] and r["status"] != "current":
        reasons.append(f"version:not_latest({r['status']}" + (f";current={r['current_accession']}"
                                                                if r["current_accession"] else "") + ")")
    if F.levels and r["level"] not in F.levels:
        reasons.append(f"level:{r['level'] or 'missing'}")
    if F.refseq_category:
        want = {x.lower() for x in F.refseq_category}
        cat = "reference" if r["refseq_category"] == "reference genome" else "na"
        if cat not in {("reference" if w.startswith("reference") else "na") for w in want}:
            reasons.append(f"refseq_category:{r['refseq_category'] or 'na'}")
    if F.exclude_atypical and r["atypical"]:
        reasons.append("atypical:" + ("|".join(r["atypical_warnings"]) or "yes"))
    if F.exclude_mag and r["mag"]:
        reasons.append("mag")
    if F.exclude_contaminated and r["contaminated"]:
        reasons.append("contaminated")
    if F.exclude_alternate and "alternate" in r["assembly_type"].lower():
        reasons.append("alternate_haplotype")
    if F.exclude_mito_only and r["mito_only"]:
        reasons.append("mitogenome_only(<1Mb)")
    if F.exclude_ani_failed and r["ani_status"].lower() == "failed":
        reasons.append("ani:failed")
    d = r["release_date"]
    if F.released_after or F.released_before:
        if not d:
            (reasons if F.if_missing == "drop" else notes).append("missing:release_date")
        else:
            if F.released_after and d < F.released_after:
                reasons.append(f"released_before:{F.released_after}")
            if F.released_before and d > F.released_before:
                reasons.append(f"released_after:{F.released_before}")

    def numeric(opt, field, ok, label):
        thr = getattr(F, opt)
        if thr is None:
            return
        v = r[field]
        if v is None:
            (reasons if F.if_missing == "drop" else notes).append(f"missing:{field}")
        elif not ok(v, thr):
            reasons.append(f"{label}:{v:g}")
    numeric("min_size", "length", lambda v, t: v >= t, "size_below_min")
    numeric("max_size", "length", lambda v, t: v <= t, "size_above_max")
    numeric("max_contigs", "contigs", lambda v, t: v <= t, "contigs_above_max")
    numeric("min_contig_n50", "contig_n50", lambda v, t: v >= t, "contig_n50_below_min")
    numeric("min_scaffold_n50", "scaffold_n50", lambda v, t: v >= t, "scaffold_n50_below_min")
    numeric("min_busco", "busco", lambda v, t: v >= t, "busco_below_min")
    numeric("min_checkm_completeness", "checkm_completeness", lambda v, t: v >= t * 100, "checkm_completeness_below_min")
    numeric("max_checkm_contamination", "checkm_contamination", lambda v, t: v <= t * 100,
            "checkm_contamination_above_max")
    if F.min_busco is not None and r["busco"] is not None and r["busco_from"].startswith("pair:"):
        notes.append(f"busco_from_{r['busco_from']}")
    if F.annotated == "yes" and not r["annotated"]:
        reasons.append("not_annotated")
    if F.annotated == "no" and r["annotated"]:
        reasons.append("annotated")
    if F.species and not _name_match(r, F.species, F.fuzzy_names):
        reasons.append("species:not_in_list")
    if F.exclude_species:
        hit = _name_match(r, F.exclude_species, F.fuzzy_names)
        if hit:
            reasons.append(f"species:excluded({hit})")
    if F.genus and not _genus_match(r, F.genus, F.fuzzy_names):
        reasons.append("genus:not_in_list")
    if F.taxids and not _taxid_match(r, F.taxids):
        reasons.append("taxid:not_in_list" + ("" if r["ancestors"] else "(no lineage)"))
    if F.exclude_taxids:
        hit = _taxid_match(r, F.exclude_taxids)
        if hit:
            reasons.append(f"taxid:excluded({hit})")
    if F.needs_inventory():
        inv = r["inv"]
        if inv is None:
            reasons.append("inventory:accession_not_in_inventory")
        else:
            have = {x.strip().lower() for x in (inv.get("data_types_derived") or "").split("+") if x.strip()}
            for t in F.require_data:
                if t.lower() not in have:
                    reasons.append(f"data:no_{t}")
            if F.same_sample_mito and not (inv.get("mito_source_derived") or "").startswith("same sample"):
                reasons.append("mito:no_same_sample_mitogenome")
            for col, op, val, text in F.where:
                if col not in inv:
                    raise UsageError(f"--where {text!r}: inventory has no column {col!r}")
                ok = _where_ok(inv[col], op, val)
                if ok is None:
                    (reasons if F.if_missing == "drop" else notes).append(f"missing:{col}")
                elif not ok:
                    reasons.append(f"where:{text}")
    return reasons, notes


def pair_links(records):
    """{accession: set of exact-version twins}, built in both directions: a report's paired_accession is not
    always mirrored (live: GCF_000326865.1 -> GCA_000326865.1, but GCA_000326865.1 -> GCF_000326865.2)."""
    links = {}
    for r in records:
        if r["paired"]:
            links.setdefault(r["accession"], set()).add(r["paired"])
            links.setdefault(r["paired"], set()).add(r["accession"])
    return links


def _twins(r, links):
    return sorted(links.get(r["accession"], ())) if links is not None else ([r["paired"]] if r["paired"] else [])


def _excluded(r, ex_full, ex_base, links=None):
    for a in [r["accession"]] + _twins(r, links):
        if a and (a in ex_full or split_acc(a)[1] in ex_base):
            return a
    return None


def rank_key(r):
    """Best-first ordering inside a species. The first six elements are core.representative's rule (the one the
    inventory marks representative_derived): nuclear genome > not alternate > RefSeq 'reference genome' >
    assembly level > contig N50 (kb, 0.1 kb) > newer release; then scaffold N50, RefSeq over GenBank and the
    accession, so the order is total and reproducible."""
    row = r["row"]
    return (row["assembly_content_derived"] == "nuclear genome", "alternate" not in r["assembly_type"].lower(),
            r["refseq_category"] == "reference genome", core.LEVEL_ORDER.get(r["level"], 0),
            core.num(row["contig_N50_kb"]), r["release_date"], r["scaffold_n50"] or 0, r["prefix"] == "GCF",
            r["accession"])


def rank_text(r):
    k = rank_key(r)
    return (f"nuclear={int(k[0])};primary={int(k[1])};reference={int(k[2])};level={r['level'] or '-'};"
            f"contigN50_kb={k[4]:g};released={k[5] or '-'};scaffoldN50={k[6]:g};refseq={int(k[7])}")


def select(records, F):
    """Run every stage; returns (selected_records_in_rank_order, decisions).
    decisions: {accession: {"decision": selected|filtered, "stage", "reasons": [...], "notes": [...],
    "rank": n within species or ""}}. Stages, in order:
      1 record   - per-record filters (all reasons collected)
      2 exclude  - --exclude-accessions (a listed accession also removes its GCA/GCF twin)
      3 pair     - --source prefer-refseq / prefer-genbank: of a twin pair that both passed, keep one
      4 cap      - --max-per-species / --best-per-species, --max-per-genus"""
    dec = {}
    alive = []
    for r in records:
        reasons, notes = record_reasons(r, F)
        dec[r["accession"]] = {"decision": "filtered" if reasons else "selected", "stage": "record" if reasons else "",
                               "reasons": reasons, "notes": notes, "rank": ""}
        if not reasons:
            alive.append(r)
    links = pair_links(records)
    ex_full = {a for a in F.exclude_accessions if split_acc(a)[2] is not None}
    ex_base = {split_acc(a)[1] for a in F.exclude_accessions if split_acc(a)[2] is None}
    keep = []
    for r in alive:
        hit = _excluded(r, ex_full, ex_base, links)
        if hit:
            dec[r["accession"]].update(decision="filtered", stage="exclude", reasons=[f"exclude_list:{hit}"])
        else:
            keep.append(r)
    alive = keep
    if F.source in ("prefer-refseq", "prefer-genbank"):
        want = "GCF" if F.source == "prefer-refseq" else "GCA"
        by_acc = {r["accession"]: r for r in alive}
        keep = []
        for r in alive:
            twins = _twins(r, links)
            pref = [by_acc[t] for t in twins if t in by_acc and by_acc[t]["prefix"] == want]
            if pref and r["prefix"] != want:
                dec[r["accession"]].update(decision="filtered", stage="pair",
                                           reasons=[f"pair:{'refseq' if want == 'GCF' else 'genbank'}_preferred"
                                                    f"({pref[0]['accession']})"])
            else:
                if twins and not any(t in by_acc for t in twins) and r["prefix"] != want:
                    dec[r["accession"]]["notes"].append(f"twin_{r['paired'] or twins[0]}_not_eligible")
                keep.append(r)
        alive = keep
    # ranks within species (after pairing so a GCA/GCF twin does not take two places)
    by_sp = {}
    for r in alive:
        by_sp.setdefault(r["species"], []).append(r)
    for sp in by_sp:
        by_sp[sp].sort(key=rank_key, reverse=True)
        for i, r in enumerate(by_sp[sp], 1):
            dec[r["accession"]]["rank"] = i
    if F.max_per_species:
        n = int(F.max_per_species)
        for sp, rs in by_sp.items():
            for r in rs[n:]:
                dec[r["accession"]].update(decision="filtered", stage="cap",
                                           reasons=[f"species_cap:rank_{dec[r['accession']]['rank']}>{n}"
                                                    f"(best={rs[0]['accession']})"])
            by_sp[sp] = rs[:n]
    if F.max_per_genus:
        n = int(F.max_per_genus)
        by_genus = {}
        for sp, rs in by_sp.items():
            by_genus.setdefault(rs[0]["genus"], []).append(rs)
        for g, groups in by_genus.items():
            if not g:
                for rs in groups:
                    for r in rs:
                        dec[r["accession"]]["notes"].append("genus_unknown:not_capped")
                continue
            # species ordered by their best assembly; round-robin: 1st of each species, then 2nd of each ...
            groups.sort(key=lambda rs: rank_key(rs[0]), reverse=True)
            order = []
            for i in range(max(len(rs) for rs in groups)):
                order += [rs[i] for rs in groups if i < len(rs)]
            for r in order[n:]:
                dec[r["accession"]].update(decision="filtered", stage="cap", reasons=[f"genus_cap:{g}>{n}"])
            keep_ids = {r["accession"] for r in order[:n]}
            for rs in groups:
                rs[:] = [r for r in rs if r["accession"] in keep_ids]
    sel = [r for sp in sorted(by_sp) for r in by_sp[sp]]
    return sel, dec


# ---------------------------------------------------------------- manifest / incremental update
def entry_base(acc, e):
    return e.get("base") or split_acc(acc)[1]


def _ver(e):
    v = e.get("version")
    return None if v in (None, "") else int(v)


def current_pointers(entries):
    """{base: accession}: per assembly the highest version recorded complete (else the highest not
    superseded). Manifest schema 2 keys entries by the full versioned accession; this is the 'current' map."""
    best = {}
    for acc, e in entries.items():
        if e.get("status") == "superseded":
            continue
        k = (e.get("status") == "complete", _ver(e) or 0, acc)
        b = entry_base(acc, e)
        if b not in best or k > best[b][0]:
            best[b] = (k, acc)
    return {b: v[1] for b, v in sorted(best.items())}


def plan_update(selected, manifest, formats, file_ok=lambda p, md5: True):
    """Compare the selection with the local manifest ({accession: entry}, schema 2). Returns (todo, report_rows).
    todo: [(record, action)] with action new|updated|incomplete; unchanged ones are not in todo.
    Each version is tracked on its own, so selecting two versions of one assembly never makes them replace
    each other. An entry is 'complete' for the requested formats when every format is either collected (file
    present and md5 still matching via file_ok) or recorded as absent from NCBI's package (formats_absent)."""
    by_base = {}
    for acc, e in manifest.items():
        by_base.setdefault(entry_base(acc, e), []).append((acc, e))
    todo, rows = [], []
    for r in selected:
        e = manifest.get(r["accession"])
        if e is None:
            others = [(acc, x) for acc, x in by_base.get(r["base"], []) if x.get("status") != "superseded"
                      and _ver(x) is not None and r["version"] is not None]
            older = sorted((x for x in others if _ver(x[1]) < r["version"]), key=lambda x: _ver(x[1]))
            newer = [acc for acc, x in others if _ver(x) > r["version"]]
            if older and not newer:
                todo.append((r, "updated"))
                rows.append({"accession": r["accession"], "action": "updated", "previous": older[-1][0],
                             "detail": f"v{_ver(older[-1][1])} -> v{r['version']}"})
            else:
                todo.append((r, "new"))
                rows.append({"accession": r["accession"], "action": "new", "previous": ",".join(sorted(newer)),
                             "detail": "manifest also holds a newer version of this assembly" if newer else ""})
            continue
        have = {f["format"] for f in e.get("files", []) if file_ok(f["path"], f.get("md5"))}
        missing = [f for f in formats if f not in have and f not in e.get("formats_absent", [])]
        if e.get("status") != "complete" or missing:
            todo.append((r, "incomplete"))
            rows.append({"accession": r["accession"], "action": "incomplete", "previous": "",
                         "detail": "missing: " + (",".join(missing) or "previous run failed")})
        else:
            rows.append({"accession": r["accession"], "action": "unchanged", "previous": "", "detail": ""})
    return todo, rows


def classify_gone(manifest, selected, pool, lookup):
    """Manifest entries ({accession: entry}) whose accession is not in the selection.
    pool: every record fetched this run (selected or not); lookup: {accession: report-record or None} for
    manifest accessions absent from the pool (queried with all_assemblies; None = NCBI returned nothing).
    Returns report rows: superseded (a newer version was selected; never an older one), replaced (NCBI status
    previous), suppressed_or_withdrawn (NCBI no longer returns it), no_longer_selected (still current, filtered
    out now)."""
    sel_acc = {r["accession"] for r in selected}
    sel_base = {}
    for r in selected:
        if r["base"] not in sel_base or (r["version"] or 0) > (sel_base[r["base"]]["version"] or 0):
            sel_base[r["base"]] = r
    by_acc = {r["accession"]: r for r in pool}
    rows = []
    for key, e in sorted(manifest.items()):
        acc = e.get("accession", "") or key
        if e.get("status") == "superseded" or acc in sel_acc:
            continue
        s = sel_base.get(entry_base(key, e))
        if s is not None and s["version"] is not None and _ver(e) is not None and s["version"] > _ver(e):
            rows.append({"accession": acc, "action": "superseded", "previous": "",
                         "detail": f"superseded_by={s['accession']}"})
            continue
        rec = by_acc.get(acc, lookup.get(acc))
        if acc in lookup and lookup[acc] is None and acc not in by_acc:
            rows.append({"accession": acc, "action": "suppressed_or_withdrawn", "previous": "",
                         "detail": "NCBI Datasets returns no report for this accession (suppressed, withdrawn or "
                                   "moved); local files kept"})
        elif rec is not None and rec["status"] and rec["status"] != "current":
            rows.append({"accession": acc, "action": "replaced", "previous": "",
                         "detail": f"NCBI status {rec['status']}"
                                   + (f"; current={rec['current_accession']}" if rec["current_accession"] else "")})
        else:
            rows.append({"accession": acc, "action": "no_longer_selected", "previous": "",
                         "detail": "still at NCBI but filtered out by this run's options; local files kept"})
    return rows


# ---------------------------------------------------------------- package files, naming, md5
def classify_member(name):
    """Path inside a datasets package -> format (None for files not collected).
    ncbi_dataset/data/<ACC>/<file>; the genome FASTA is <ACC>_<asm-name>_genomic.fna (other *.fna are rna/cds)."""
    parts = name.split("/")
    if len(parts) < 2:
        return None
    base = parts[-1]
    if base == "assembly_data_report.jsonl":
        return "summary"
    if len(parts) < 4 or parts[-3] != "data":
        return None
    if base == "cds_from_genomic.fna":
        return "cds"
    if base == "rna.fna":
        return "rna"
    if base == "protein.faa":
        return "protein"
    if base == "genomic.gff":
        return "gff3"
    if base == "genomic.gtf":
        return "gtf"
    if base == "genomic.gbff":
        return "gbff"
    if base == "sequence_report.jsonl":
        return "seq-report"
    if base.endswith("_genomic.fna") or base.endswith(".fna") and base.startswith(parts[-2]):
        return "genome"
    return None


def parse_md5(text):
    """md5sum.txt of a datasets package -> {relative path: md5}."""
    out = {}
    for ln in text.splitlines():
        p = ln.strip().split(None, 1)
        if len(p) == 2 and re.fullmatch(r"[0-9a-fA-F]{32}", p[0]):
            out[p[1].lstrip("*").strip()] = p[0].lower()
    return out


def safe_name(s):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_") or "unknown"


def target_name(rec, fmt, member, rename):
    """Collected file name. accession: GCF_x.1_genomic.fna; species: Genus_species_GCF_x.1_genomic.fna;
    legacy (ncbi_datasets_v9.3 --mode): genome FASTA keeps its NCBI name (accession added when absent), other
    files get <acc>_<original name> with .gff -> .gff3."""
    acc = rec["accession"]
    orig = member.split("/")[-1]
    if rename == "legacy":
        if fmt == "genome":
            return orig if acc in orig else f"{acc}_{orig}"
        if fmt == "summary":
            return f"{acc}_assembly_data_report.jsonl"
        n = orig[:-4] + ".gff3" if orig.endswith(".gff") else orig
        return f"{acc}_{n}"
    stem = acc if rename == "accession" else f"{safe_name(rec['species'] or rec['organism'])}_{acc}"
    return stem + SUFFIX[fmt]


def target_dir(rec, fmt, layout):
    """Relative directory: flat '' ; by-assembly <acc>/ ; by-format <format>/."""
    return {"flat": "", "by-assembly": rec["accession"], "by-format": fmt}[layout]


def rest_include(formats):
    return [REST_TYPES[f] for f in formats if f in REST_TYPES]
