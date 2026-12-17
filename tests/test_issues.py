"""Offline tests of the fixes for GitHub issues #1-#6 (GoaT failure, mito-RNA pairs, mito list, SRA 408, refs)."""
import builtins
import importlib.util
import json
import os
import re
import sys
import urllib.parse
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import core  # noqa: E402
import genome_inventory as gi  # noqa: E402
import mitorefs as mr  # noqa: E402
import ncbi  # noqa: E402
from ncbi import NcbiError  # noqa: E402


# ---------------------------------------------------------------- #4 / #6: SRA batches and pages

def test_fetch_sra_splits_failing_batch_and_resumes_from_parts(monkeypatch, tmp_path):
    calls = []

    def fake_batch(cl, term, n, xml, retries):
        calls.append(n)
        if n > 2:                                   # big OR query -> HTTP 408
            raise NcbiError("HTTP Error 408: Request Timeout")
        ids = re.findall(r"txid(\d+)", term)
        return {"runinfo": [{"Run": f"SRR{t}", "TaxID": t} for t in ids], "xml": {}}
    monkeypatch.setattr(gi, "_sra_batch", fake_batch)
    taxa = [str(i) for i in range(1, 11)]
    d = gi.fetch_sra(None, taxa, batch=10, part_dir=tmp_path / "parts")
    assert sorted(r["Run"] for r in d["runinfo"]) == sorted(f"SRR{t}" for t in taxa)
    assert calls[0] == 10 and sorted(set(calls)) == [1, 2, 3, 5, 10]       # 10 -> 5+5 -> 2+3 -> 1+2
    calls.clear()
    monkeypatch.setattr(gi, "_sra_batch", lambda *a: pytest.fail("finished batch refetched"))
    d2 = gi.fetch_sra(None, taxa, batch=10, part_dir=tmp_path / "parts")
    assert sorted(r["Run"] for r in d2["runinfo"]) == sorted(r["Run"] for r in d["runinfo"])


def test_fetch_sra_single_taxon_failure_raises(monkeypatch):
    def boom(*a):
        raise NcbiError("HTTP Error 408")
    monkeypatch.setattr(gi, "_sra_batch", boom)
    with pytest.raises(NcbiError):
        gi.fetch_sra(None, ["1"], batch=10)


def test_fetch_sra_extra_term_and_default_batch(monkeypatch):
    terms = []
    monkeypatch.setattr(gi, "_sra_batch", lambda cl, term, n, xml, r: terms.append((term, xml)) or
                        {"runinfo": [], "xml": {}})
    gi.fetch_sra(None, [str(i) for i in range(25)], extra_term='"transcriptomic"[Source]', xml=False)
    assert gi.SRA_BATCH == 10 and len(terms) == 3
    assert all(t.endswith(' AND "transcriptomic"[Source]') and t.startswith("(txid") and not x for t, x in terms)


def test_efetch_history_halves_failing_page():
    seen = []

    def transport(url, data=None):
        q = dict(urllib.parse.parse_qsl(url.split("?", 1)[1]))
        start, n = int(q["retstart"]), int(q["retmax"])
        if n > 50:
            raise OSError("HTTP Error 408: Request Timeout")
        seen.append((start, n))
        return "Run,x\n" + "".join(f"R{i},1\n" for i in range(start, min(start + n, 120)))
    cl = ncbi.Client("a@b", "", transport=transport, sleep=lambda *_: None)
    hist = {"count": 120, "webenv": "W", "query_key": "1"}
    pages = list(cl.efetch_history("sra", hist, rettype="runinfo", retmode="text", page=200, min_page=20, retries=1))
    assert seen == [(0, 50), (50, 50), (100, 50)]
    rows = [r for p in pages for r in core.parse_runinfo(p)]
    assert [r["Run"] for r in rows] == [f"R{i}" for i in range(120)]
    with pytest.raises(NcbiError):                      # without min_page the old behaviour: raise
        list(cl.efetch_history("sra", hist, rettype="runinfo", retmode="text", page=200, retries=1))


# ---------------------------------------------------------------- #1: GoaT failure is not 0

class _Cache:
    def get(self, name, fn, refresh=False):
        return fn()


def test_goat_failure_reported_not_zero(monkeypatch):
    def fail(cl, taxid):
        raise NcbiError("ProxyError: tunnel connection failed")
    monkeypatch.setattr(gi, "fetch_goat", fail)
    goat, status = gi.goat_check(None, _Cache(), "6340")
    assert goat == {} and status.startswith("FAILED (not checked)") and "ProxyError" in status
    c = gi.goat_counts(status, [])
    assert c["GoaT species in pipeline without NCBI assembly"] != 0
    assert "FAILED" in c["GoaT species in pipeline without NCBI assembly"]
    assert gi.goat_qc(status) and "NOT checked" in gi.goat_qc(status)[0][3]
    monkeypatch.setattr(gi, "fetch_goat", lambda cl, t: {"assemblies": [], "species": []})
    goat, status = gi.goat_check(None, _Cache(), "6340")
    assert status == "ok" and gi.goat_counts(status, [])["GoaT species in pipeline without NCBI assembly"] == 0
    assert gi.goat_qc(status) == []


def test_goat_proxy_option(monkeypatch):
    modes = []

    class Stop(Exception):
        pass

    def fake_client(email, key, transport=None):
        modes.append(transport)
        raise Stop
    monkeypatch.setattr(gi, "Client", fake_client)
    monkeypatch.setattr(gi, "make_transport", lambda mode, log=None: mode)
    with pytest.raises(Stop):
        gi.main(["Annelida", "--goat-proxy", "env"])
    assert modes == ["direct"]          # NCBI client first; the GoaT client is separate (tested via goat_check)
    with pytest.raises(SystemExit):
        gi.main(["Annelida", "--goat-proxy", "bogus"])


# ---------------------------------------------------------------- #2: mitogenome x RNA pairs

def test_mito_rna_pairs_levels_and_recommended_run():
    asm = [{"assembly_accession": "GCA_1.1", "biosample": "SAMEA1", "organism_name": "Sp a", "tax_id": "9",
            "_levels": {"in_assembly": ["OX1.1"], "same_biosample": [], "linked_run_biosample": ["MT2.1"],
                        "substitute": ["XX9.1"]}}]
    mitos = [{"accession": "OX1.1", "length": 15000, "biosample": ""},
             {"accession": "MT2.1", "length": 15500, "biosample": "SAMN9"},
             {"accession": "XX9.1", "length": 15000, "biosample": "SAMN8"}]

    def rna(run, bs, sel="RANDOM", layout="PAIRED", gb=5, cat="RNA-seq"):
        return {"Run": run, "BioSample": bs, "category_derived": cat, "LibrarySelection": sel,
                "LibraryLayout": layout, "bases_Gb": gb, "linked_assemblies_derived": "GCA_1.1:same BioProject"}
    runs = [rna("R_unk", "SAMEA3", gb=50), rna("R_diff", "SAMEA2"), rna("R_same_single", "SAMEA1", layout="SINGLE"),
            rna("R_same_polya", "SAMEA1", sel="PolyA", gb=1), rna("R_wgs", "SAMEA1", cat="WGS_short")]
    attrs = {"SAMEA1": {"tolid": "x1"}, "SAMEA2": {"tolid": "x2"}}
    rows = core.mito_rna_pairs(asm, runs, mitos, {}, attrs)
    by = {(r["mito_accession"], r["Run"]): r for r in rows}
    assert not any(r["Run"] == "R_wgs" for r in rows)
    assert not any(r["mito_accession"] == "XX9.1" for r in rows)            # SUBSTITUTE never paired
    assert by[("OX1.1", "R_same_polya")]["pair_level"] == 1                # mito BioSample = assembly BioSample
    assert by[("OX1.1", "R_diff")]["pair_level"] == 2
    assert by[("OX1.1", "R_unk")]["pair_level"] == 3
    rec = [r for r in rows if r["recommended_run"] == "Y"]
    assert {r["mito_accession"]: r["Run"] for r in rec} == {"OX1.1": "R_same_polya", "MT2.1": "R_same_polya"}
    assert by[("MT2.1", "R_same_polya")]["pair_level"] == 3                # SAMN9 vs SAMEA1: no evidence
    assert set(core.PAIR_COLS) <= set(rows[0])


# ---------------------------------------------------------------- fake NCBI for mito / refs

# taxid: (name, rank, parent)
TREE = {"5": ("Polychaeta", "class", None), "4": ("Phyllodocida", "order", "5"), "1": ("Nereididae", "family", "4"),
        "10": ("Perinereis", "genus", "1"), "20": ("Neanthes", "genus", "1"),
        "100": ("Perinereis aibuhitensis", "species", "10"), "101": ("Perinereis nuntia", "species", "10"),
        "102": ("Perinereis linea", "species", "10"), "103": ("Perinereis vallata", "species", "10"),
        "201": ("Neanthes acuminata", "species", "20"), "202": ("Neanthes succinea", "species", "20")}
SYN = {"Nereis vallata": "103"}


def lineage(t):
    out = []
    p = TREE[t][2]
    while p:
        out.insert(0, p)
        p = TREE[p][2]
    return out


def tax_xml(ids):
    def node(t):
        return f"<TaxId>{t}</TaxId><ScientificName>{TREE[t][0]}</ScientificName><Rank>{TREE[t][1]}</Rank>"
    body = "".join(
        f"<Taxon>{node(t)}<LineageEx>{''.join(f'<Taxon>{node(a)}</Taxon>' for a in lineage(t))}</LineageEx>"
        "<MitoGeneticCode><MGCId>5</MGCId><MGCName>Invertebrate Mitochondrial</MGCName></MitoGeneticCode></Taxon>"
        for t in ids if t in TREE)
    return f"<TaxaSet>{body}</TaxaSet>"


def genbank(acc, org, n_pcg=13, seq="ACGT" * 30, unverified=False):
    genes = list(mr.PCGS)[:n_pcg]
    names = {"cox1": "COX1", "cob": "CYTB", "nad4l": "ND4L", "atp8": "ATP8"}
    feats = "".join(f'     CDS             {i * 3 + 1}..{i * 3 + 3}\n                     /gene="{names.get(g, g)}"\n'
                    '                     /transl_table=5\n'
                    '                     /translation="MLKVLLSSLLLLSSLLLLSSLLLLSSLLLLSSLLLLSSLLLLSSLLLLSSLLLL\n'
                    '                     SSLL"\n' for i, g in enumerate(genes))
    lines = "".join(f"{i + 1:>9} {seq[i:i + 60].lower()}\n" for i in range(0, len(seq), 60))
    d = ("UNVERIFIED: " if unverified else "") + f"{org} mitochondrion, complete genome."
    return (f"LOCUS       {acc.split('.')[0]}  {len(seq)} bp    DNA     circular INV 01-JAN-2024\n"
            f"DEFINITION  {d}\nACCESSION   {acc.split('.')[0]}\nVERSION     {acc}\nKEYWORDS    .\n"
            f"SOURCE      mitochondrion {org}\n  ORGANISM  {org}\n            Eukaryota; Annelida.\n"
            "FEATURES             Location/Qualifiers\n     source          1..120\n"
            f'                     /organism="{org}"\n{feats}ORIGIN\n{lines}//\n')


class FakeNcbi:
    """Records: accession -> (taxid, length, n_pcg). esearch on nuccore honours txid / SLEN of the term."""

    def __init__(self, recs):
        self.recs = recs
        self.hist = {}
        self.gb_calls = 0
        self.fetched = []

    def esearch(self, db, term, retmax=0, retries=None):
        if db == "taxonomy":
            name = re.match(r'"(.+)"\[', term).group(1)
            ids = [t for t, v in TREE.items() if v[0] == name] or ([SYN[name]] if name in SYN else [])
            return {"count": len(ids), "ids": ids, "webenv": "", "query_key": ""}
        t = re.search(r"txid(\d+)", term).group(1)
        lo, hi = map(int, re.search(r"(\d+):(\d+)\[SLEN\]", term).groups())
        hits = [a for a, (tx, ln, _) in self.recs.items() if (tx == t or t in lineage(tx)) and lo <= ln <= hi]
        key = str(len(self.hist))
        self.hist[key] = hits
        return {"count": len(hits), "ids": [], "webenv": "W", "query_key": key}

    def esummary_history(self, db, h, page=400):
        res = {"uids": []}
        self.fetched.append(h["query_key"])
        for i, a in enumerate(self.hist[h["query_key"]]):
            tx, ln, _ = self.recs[a]
            res["uids"].append(str(i))
            res[str(i)] = {"accessionversion": a, "title": f"{TREE[tx][0]} mitochondrion, complete genome",
                           "slen": ln, "taxid": int(tx), "organism": TREE[tx][0], "biosample": "",
                           "topology": "circular" if a.startswith("NC_") else "linear", "completeness": "complete",
                           "createdate": "2024/01/01", "sourcedb": "refseq" if a.startswith("NC_") else "insd"}
        yield {"result": res}

    def efetch_ids(self, db, ids, rettype="", retmode="xml"):
        if db == "taxonomy":
            return tax_xml(ids)
        self.gb_calls += 1
        return "".join(genbank(a, TREE[self.recs[a][0]][0], self.recs[a][2]) for a in ids)


RECS = {"MT100.1": ("100", 15000, 13), "NC_101.1": ("101", 15500, 13), "MT101.1": ("101", 16000, 13),
        "MT102.1": ("102", 15800, 12), "MT103.1": ("103", 15200, 13), "MT201.1": ("201", 15100, 13),
        "MT202.1": ("202", 9000, 13)}


@pytest.fixture
def fake(monkeypatch):
    f = FakeNcbi(RECS)
    monkeypatch.setattr(mr, "Client", lambda *a, **k: f)
    monkeypatch.setattr(mr, "make_transport", lambda mode, log=None: mode)
    return f


# ---------------------------------------------------------------- #3: mito list

def test_mito_docsums_split_when_over_esearch_cap(monkeypatch):
    f = FakeNcbi(RECS)
    monkeypatch.setattr(mr, "ESEARCH_MAX", 2)
    recs = mr.fetch_mito_docsums(f, "5", 10000, 60000)
    assert sorted(m["accession"] for m in recs) == sorted(a for a, v in RECS.items() if v[1] >= 10000)
    assert f.fetched and all(len(f.hist[k]) <= 2 for k in f.fetched)          # only split ranges are fetched


def test_one_per_species_prefers_refseq_then_circular_then_longest():
    tax = {"101": {"species": "Perinereis nuntia"}}
    a = {"accession": "MT1.1", "tax_id": "101", "length": 17000, "topology": "linear"}
    b = {"accession": "MT2.1", "tax_id": "101", "length": 15000, "topology": "circular"}
    c = {"accession": "NC_1.1", "tax_id": "101", "length": 14000, "topology": "linear"}
    assert mr.one_per_species([a, b], tax)[0][0] is b
    assert mr.one_per_species([a, b, c], tax)[0][0] is c
    assert mr.one_per_species([a, {**a, "accession": "MT3.1", "length": 17500}], tax)[0][0]["accession"] == "MT3.1"


def test_mito_mode_writes_one_row_per_species(fake, tmp_path, capsys):
    assert gi.main(["mito", "Nereididae", "-o", str(tmp_path)]) == 0
    rows = (tmp_path / "Nereididae_mitogenome_list.tsv").read_text().splitlines()
    head = rows[0].split("\t")
    got = {r.split("\t")[head.index("organism")]: r.split("\t")[head.index("accession")] for r in rows[1:]}
    assert got == {"Perinereis aibuhitensis": "MT100.1", "Perinereis nuntia": "NC_101.1",
                   "Perinereis linea": "MT102.1", "Perinereis vallata": "MT103.1", "Neanthes acuminata": "MT201.1"}
    assert "class" in head and rows[1].split("\t")[head.index("class")] == "Polychaeta"
    assert list(tmp_path.glob("Nereididae_mitogenomes_*.xlsx"))


def test_sra_join_flags_same_individual_and_same_species():
    tax = {"101": {"species": "Perinereis nuntia"}}
    m1 = {"accession": "NC_101.1", "tax_id": "101", "organism": "Perinereis nuntia", "biosample": ""}
    m2 = {"accession": "MT101.1", "tax_id": "101", "organism": "Perinereis nuntia", "biosample": "SAMN1"}
    runs = [{"Run": "SRR1", "TaxID": "101", "BioSample": "SAMN1", "spots": "10", "bases": "1000000000"},
            {"Run": "SRR2", "TaxID": "101", "BioSample": "SAMN2", "spots": "5", "bases": "1"}]
    rows = mr.sra_join([m1], {"Perinereis nuntia": [m1, m2]}, runs, tax, {}, {})
    by = {r["Run"]: r for r in rows}
    assert by["SRR1"]["pair"].startswith("A") and by["SRR1"]["mito_accession"] == "MT101.1"
    assert by["SRR2"]["pair"].startswith("B") and by["SRR2"]["mito_accession"] == "NC_101.1"


# ---------------------------------------------------------------- #5: refs

def test_norm_pcg_names_and_products():
    for g, want in [("COX1", "cox1"), ("COI", "cox1"), ("coxIII", "cox3"), ("ND4L", "nad4l"), ("nad4", "nad4"),
                    ("NADH6", "nad6"), ("CYTB", "cob"), ("Cob", "cob"), ("ATPase8", "atp8"), ("rrnL", "")]:
        assert mr.norm_pcg(g) == want, g
    assert mr.norm_pcg("", "cytochrome c oxidase subunit II") == "cox2"
    assert mr.norm_pcg("", "NADH dehydrogenase subunit 4L") == "nad4l"
    assert mr.norm_pcg("", "ATP synthase F0 subunit 6") == "atp6"
    assert mr.norm_pcg("", "apocytochrome b") == "cob"


def test_parse_genbank_counts_pcgs_and_sequence():
    g = mr.parse_genbank(genbank("NC_9.1", "Perinereis nuntia") + genbank("MT9.1", "X y", n_pcg=11))
    assert [x["accession"] for x in g] == ["NC_9.1", "MT9.1"]
    assert len(g[0]["pcgs"]) == 13 and g[0]["cds_n"] == 13 and g[0]["transl_tables"] == {"5"}
    assert g[0]["seq"] == "ACGT" * 30 and g[0]["length"] == 120 and len(g[1]["pcgs"]) == 11


def test_refs_rank_fallback_exclusions_and_outputs(fake, tmp_path, capsys):
    rc = gi.main(["refs", "Perinereis aibuhitensis", "-o", str(tmp_path), "-n", "2",
                  "--exclude-acc", "MT100", "--exclude-species", "Nereis vallata"])
    assert rc == 0
    tsv = (tmp_path / "refs.tsv").read_text().splitlines()
    head = tsv[0].split("\t")
    got = [(r.split("\t")[head.index("accession")], r.split("\t")[head.index("rank_found")]) for r in tsv[1:]]
    assert got == [("NC_101.1", "genus"), ("MT201.1", "family")]
    cands = (tmp_path / "refs_candidates.tsv").read_text()
    assert "MT102.1" in cands and "12 standard PCGs" in cands               # quality filter
    assert "MT100.1" not in cands and "MT103.1" not in cands                # --exclude-acc / synonym excluded
    assert "MT202.1" not in cands                                            # below --min-len 12000
    fa = (tmp_path / "refs.fasta").read_text()
    assert fa.count(">") == 2 and (tmp_path / "refs" / "NC_101.1.fasta").exists()
    assert (tmp_path / "refs.gb").read_text().count("//\n") == 2
    out = capsys.readouterr().out
    assert "genetic code" in out and "5 Invertebrate Mitochondrial" in out
    calls = fake.gb_calls                                                    # GenBank cached per record
    assert gi.main(["refs", "Perinereis aibuhitensis", "-o", str(tmp_path), "-n", "2",
                    "--exclude-acc", "MT100", "--exclude-species", "Nereis vallata"]) == 0
    assert fake.gb_calls == calls


def _load_rna2mt_io():
    """Return rna2mt's ``_io`` module, or None when it cannot be used.

    The location comes from ``RNA2MT_DIR`` when set (a directory containing
    ``rna2mt/_io.py`` or a path to ``_io.py`` itself); otherwise an installed
    ``rna2mt`` package is tried.  Unreadable paths and permission errors count
    as "not available" so callers skip instead of erroring.
    """
    base = os.environ.get("RNA2MT_DIR", "").strip()
    if base:
        p = Path(base)
        try:
            if p.is_dir():
                p = p / "rna2mt" / "_io.py"
            if not p.exists():
                return None
            spec = importlib.util.spec_from_file_location("rna2mt_io", p)
            if spec is None or spec.loader is None:
                return None
            io_mod = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(io_mod)
            return io_mod
        except (OSError, ImportError):
            return None
    try:
        import rna2mt._io as io_mod  # type: ignore[import-not-found]
        return io_mod
    except (ImportError, OSError):
        return None


def test_refs_fasta_readable_by_rna2mt(fake, tmp_path):
    assert gi.main(["refs", "Perinereis aibuhitensis", "-o", str(tmp_path), "-n", "3"]) == 0
    names = [ln[1:].split()[0] for ln in (tmp_path / "refs.fasta").read_text().splitlines() if ln.startswith(">")]
    assert names == ["MT100.1", "NC_101.1", "MT103.1"]          # species level first, then genus (RefSeq first)
    io_mod = _load_rna2mt_io()
    if io_mod is None:
        pytest.skip("rna2mt not installed or not readable (set RNA2MT_DIR)")
    recs = list(io_mod.read_fasta(tmp_path / "refs.fasta"))
    assert [n for n, _ in recs] == names and all(set(s) <= set("ACGTN") and len(s) == 120 for _, s in recs)


def test_rna2mt_io_loaded_from_env_dir(tmp_path, monkeypatch):
    pkg = tmp_path / "rna2mt-src" / "rna2mt"
    pkg.mkdir(parents=True)
    (pkg / "_io.py").write_text("def read_fasta(path):\n    yield 'seq', 'ACGT'\n")
    monkeypatch.setenv("RNA2MT_DIR", str(tmp_path / "rna2mt-src"))
    io_mod = _load_rna2mt_io()
    assert io_mod is not None and list(io_mod.read_fasta(tmp_path / "refs.fasta")) == [("seq", "ACGT")]
    monkeypatch.setenv("RNA2MT_DIR", str(pkg / "_io.py"))       # direct file path also works
    assert _load_rna2mt_io() is not None
    monkeypatch.setenv("RNA2MT_DIR", str(tmp_path / "missing"))
    assert _load_rna2mt_io() is None


def test_rna2mt_lookup_skips_unreadable_path(tmp_path, monkeypatch):
    locked = tmp_path / "locked"
    monkeypatch.setenv("RNA2MT_DIR", str(locked))
    real_exists = Path.exists

    def exists(self):
        if str(self).startswith(str(locked)) or str(self) == "/root/github/rna2mt/rna2mt/_io.py":
            raise PermissionError(13, "Permission denied", str(self))
        return real_exists(self)

    monkeypatch.setattr(Path, "exists", exists)
    assert _load_rna2mt_io() is None


def test_rna2mt_lookup_skips_unreadable_installed_package(monkeypatch):
    monkeypatch.delenv("RNA2MT_DIR", raising=False)
    real_import = builtins.__import__

    def import_denied(name, *args, **kwargs):
        if name == "rna2mt._io":
            raise PermissionError(13, "Permission denied", "rna2mt/_io.py")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", import_denied)
    assert _load_rna2mt_io() is None


def test_refs_fasta_skips_when_rna2mt_unreadable(fake, tmp_path, monkeypatch):
    locked = tmp_path / "locked"
    monkeypatch.setenv("RNA2MT_DIR", str(locked))
    real_exists = Path.exists

    def exists(self):
        if str(self).startswith(str(locked)) or str(self) == "/root/github/rna2mt/rna2mt/_io.py":
            raise PermissionError(13, "Permission denied", str(self))
        return real_exists(self)

    monkeypatch.setattr(Path, "exists", exists)
    with pytest.raises(pytest.skip.Exception):
        test_refs_fasta_readable_by_rna2mt(fake, tmp_path)


def test_round_robin_genera_mixes_genera():
    tax = {"1": {"genus": "A"}, "2": {"genus": "A"}, "3": {"genus": "B"}}
    c = [{"tax_id": "1", "organism": "A x"}, {"tax_id": "2", "organism": "A y"}, {"tax_id": "3", "organism": "B z"}]
    assert [x["organism"] for x in mr.round_robin_genera(c, tax)] == ["A x", "B z", "A y"]


def test_refs_unknown_synonym_fails_cleanly(fake, tmp_path):
    assert gi.main(["refs", "Perinereis aibuhitensis", "-o", str(tmp_path), "--exclude-species", "Nomen nudum"]) == 1


def test_genbank_parse_json_roundtrip_free():
    # the cached .gb text must re-parse to the same record (cache read path)
    g = mr.parse_genbank(genbank("NC_9.1", "Perinereis nuntia"))[0]
    g2 = mr.parse_genbank(g["text"])[0]
    assert json.dumps(sorted(g2["pcgs"])) == json.dumps(sorted(g["pcgs"])) and g2["seq"] == g["seq"]
