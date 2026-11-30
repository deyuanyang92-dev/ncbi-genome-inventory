"""Offline tests of genome_download.py / dlcore.py (fixtures: real Annelida Datasets reports, 2026-11-30)."""
import copy
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import core  # noqa: E402
import dlcore  # noqa: E402
import genome_download as gd  # noqa: E402
from dlcore import Filters, UsageError  # noqa: E402

REPORTS = json.loads((HERE / "fixtures" / "annelida_reports_20261130.json").read_text())
TAX = json.loads((HERE / "fixtures" / "annelida_taxonomy_20261130.json").read_text())


def recs(reports=None, inv=None):
    out = [dlcore.make_record(r, TAX.get(str(r["organism"]["tax_id"])), (inv or {}).get(r["accession"]))
           for r in (reports or REPORTS)]
    dlcore.borrow_pair_busco(out)
    return out


def rep(acc):
    return copy.deepcopy(next(r for r in REPORTS if r["accession"] == acc))


def run(F, rs=None):
    rs = rs if rs is not None else recs()
    sel, dec = dlcore.select(rs, F)
    return {r["accession"] for r in sel}, dec


def reasons(dec, acc):
    return ";".join(dec[acc]["reasons"])


# ---------------------------------------------------------------- parsing
def test_parse_formats_aliases_and_errors():
    assert dlcore.parse_formats("genome,gff,GBFF, protein") == ["genome", "gff3", "gbff", "protein"]
    assert dlcore.parse_formats("seq-report,summary,genome,genome") == ["seq-report", "summary", "genome"]
    with pytest.raises(UsageError):
        dlcore.parse_formats("genome,vcf")


def test_parse_size_fraction():
    assert dlcore.parse_size("1.5M") == 1500000 and dlcore.parse_size("500k") == 500000
    assert dlcore.parse_size("2G") == 2000000000 and dlcore.parse_size("1234") == 1234
    assert dlcore.parse_size("") is None
    with pytest.raises(UsageError):
        dlcore.parse_size("big")
    assert dlcore.parse_fraction("90") == 0.9 and dlcore.parse_fraction("0.95") == 0.95


def test_read_accession_file_legacy_input():
    lines = ["accession\n", "# comment\n", "GCA_000326865.1\tfoo\n", "GCF_000326865.2\n", "GCA_000326865.1\n",
             "\n", "'GCA_978021825\n", "junk\n"]
    accs, bad = dlcore.read_accession_file(lines)
    assert accs == ["GCA_000326865.1", "GCF_000326865.2", "GCA_978021825"]
    assert bad == ["accession", "junk"]


def test_split_acc():
    assert dlcore.split_acc("GCA_000001405.29") == ("GCA", "GCA_000001405", 29)
    assert dlcore.split_acc("GCF_000001405") == ("GCF", "GCF_000001405", None)


# ---------------------------------------------------------------- records
def test_make_record_fields():
    r = {x["accession"]: x for x in recs()}
    a = r["GCA_055472225.1"]
    assert a["atypical"] and a["contaminated"] and a["atypical_warnings"] == ["contaminated"]
    assert r["GCA_986446655.1"]["mag"]
    assert r["GCA_965119645.1"]["mito_only"]
    g = r["GCF_000326865.2"]
    assert g["source"] == "RefSeq" and g["paired"] == "GCA_000326865.1" and g["annotated"]
    assert r["GCA_000326865.1"]["annotated"] is True                # JGI submitter annotation
    assert r["GCA_978021825.2"]["annotated"] is False
    assert all(x["taxonomy_source"] == "ncbi" for x in r.values())
    assert "6340" in g["ancestors"]


def test_species_fallback_from_name_when_no_taxonomy():
    x = dlcore.make_record(rep("GCA_055472225.1"), None)
    assert x["taxonomy_source"] == "name" and len(x["species"].split()) == 2


# ---------------------------------------------------------------- per-record filters
def test_source_refseq_genbank_all():
    sel, dec = run(Filters(source="refseq", versions="all"))
    assert sel == {"GCF_000326865.2", "GCF_000326865.1"}
    assert reasons(dec, "GCA_000326865.1") == "source:not_refseq"
    sel, dec = run(Filters(source="genbank"))
    assert not any(a.startswith("GCF") for a in sel) and reasons(dec, "GCF_000326865.2") == "source:not_genbank"
    sel, _ = run(Filters(source="all", versions="all"))
    assert len(sel) == len(REPORTS)


def test_versions_latest_drops_previous_with_pointer():
    sel, dec = run(Filters(source="all"))
    assert "GCA_978021825.1" not in sel and "GCA_978021825.2" in sel
    assert reasons(dec, "GCA_978021825.1") == "version:not_latest(previous;current=GCA_978021825.2)"
    assert len(sel) == 257


def test_assembly_level_and_refseq_category():
    sel, dec = run(Filters(source="all", levels=["complete", "chromosome"]))
    assert len(sel) == sum(1 for r in recs() if r["status"] == "current" and r["level"] in ("Complete Genome", "Chromosome"))
    assert any(reasons(dec, a).startswith("level:Scaffold") for a in dec)
    sel, dec = run(Filters(source="all", refseq_category=["reference"]))
    assert sel and all(x["refseq_category"] == "reference genome" for x in recs() if x["accession"] in sel)
    with pytest.raises(UsageError):
        Filters(levels=["chromosomes"])


def test_exclude_flags():
    rs = recs()
    sel, dec = run(Filters(source="all", exclude_atypical=True, exclude_mag=True, exclude_contaminated=True,
                           exclude_alternate=True, exclude_mito_only=True), rs)
    assert "atypical:contaminated" in reasons(dec, "GCA_055472225.1")
    assert "contaminated" in dec["GCA_055472225.1"]["reasons"]          # all reasons are listed
    assert "mag" in dec["GCA_986446655.1"]["reasons"]
    assert "alternate_haplotype" in dec["GCA_945859625.1"]["reasons"]
    assert "mitogenome_only(<1Mb)" in dec["GCA_965119645.1"]["reasons"]
    for r in rs:
        if r["accession"] in sel:
            assert not (r["atypical"] or r["mag"] or r["contaminated"] or r["mito_only"])


def test_ani_failed():
    a = rep("GCA_055472225.1")
    a["average_nucleotide_identity"] = {"taxonomy_check_status": "Failed"}
    sel, dec = run(Filters(source="all", exclude_ani_failed=True), recs([a, rep("GCA_978021825.2")]))
    assert sel == {"GCA_978021825.2"} and reasons(dec, "GCA_055472225.1") == "ani:failed"


def test_release_dates_inclusive():
    rs = recs()
    d = next(r for r in rs if r["accession"] == "GCF_000326865.2")["release_date"]
    sel, _ = run(Filters(source="all", released_after=d, released_before=d), rs)
    assert "GCF_000326865.2" in sel
    assert all(x["release_date"] == d for x in rs if x["accession"] in sel)
    sel, dec = run(Filters(source="all", released_after="2025-01-01"), rs)
    assert all(x["release_date"] >= "2025-01-01" for x in rs if x["accession"] in sel)
    assert reasons(dec, "GCF_000326865.2").startswith("released_before:2025-01-01")


def test_size_contig_n50_filters():
    rs = recs()
    sel, dec = run(Filters(source="all", min_size=500e6, max_size=1.5e9, max_contigs=5000,
                           min_contig_n50=1e6, min_scaffold_n50=10e6), rs)
    for x in rs:
        if x["accession"] in sel:
            assert 500e6 <= x["length"] <= 1.5e9 and x["contigs"] <= 5000 and x["contig_n50"] >= 1e6
            assert x["scaffold_n50"] >= 10e6
    small = next(x for x in rs if x["mito_only"])["accession"]
    assert reasons(dec, small).startswith("size_below_min:")


def test_missing_values_drop_or_keep_never_silent():
    a = rep("GCA_978021825.2")
    a["assembly_stats"].pop("contig_n50")
    rs = recs([a])
    sel, dec = run(Filters(source="all", min_contig_n50=1), rs)
    assert not sel and dec["GCA_978021825.2"]["reasons"] == ["missing:contig_n50"]
    sel, dec = run(Filters(source="all", min_contig_n50=1, if_missing="keep"), recs([a]))
    assert sel and dec["GCA_978021825.2"]["notes"] == ["missing:contig_n50"]
    # unset filter: missing value irrelevant
    sel, dec = run(Filters(source="all"), recs([a]))
    assert sel and dec["GCA_978021825.2"]["notes"] == []


def test_busco_threshold_missing_and_pair_borrowing():
    gcf, gca = rep("GCF_000326865.2"), rep("GCA_000326865.1")
    gcf["annotation_info"]["busco"] = {"complete": 0.93}
    other = rep("GCA_978021825.2")
    rs = recs([gcf, gca, other])
    by = {r["accession"]: r for r in rs}
    assert by["GCA_000326865.1"]["busco"] == 0.93 and by["GCA_000326865.1"]["busco_from"] == "pair:GCF_000326865.2"
    sel, dec = run(Filters(source="all", min_busco=0.9), rs)
    assert sel == {"GCF_000326865.2", "GCA_000326865.1"}
    assert dec["GCA_978021825.2"]["reasons"] == ["missing:busco"]
    assert "busco_from_pair:GCF_000326865.2" in dec["GCA_000326865.1"]["notes"]
    sel, dec = run(Filters(source="all", min_busco=0.95), recs([gcf, gca]))
    assert not sel and dec["GCF_000326865.2"]["reasons"] == ["busco_below_min:0.93"]


def test_checkm_filters():
    a, b = rep("GCA_978021825.2"), rep("GCA_034190875.2")
    a["checkm_info"] = {"completeness": 97.5, "contamination": 1.2}
    b["checkm_info"] = {"completeness": 80.0, "contamination": 6.0}
    c = rep("GCA_055472225.1")
    rs = recs([a, b, c])
    sel, dec = run(Filters(source="all", min_checkm_completeness=0.9, max_checkm_contamination=0.05), rs)
    assert sel == {"GCA_978021825.2"}
    assert set(dec["GCA_034190875.2"]["reasons"]) == {"checkm_completeness_below_min:80",
                                                       "checkm_contamination_above_max:6"}
    assert set(dec["GCA_055472225.1"]["reasons"]) == {"missing:checkm_completeness", "missing:checkm_contamination"}


def test_annotated_yes_no():
    rs = recs()
    sel, _ = run(Filters(source="all", annotated="yes"), rs)
    assert sel and all(x["annotated"] for x in rs if x["accession"] in sel)
    assert "GCF_000326865.2" in sel and "GCA_978021825.2" not in sel
    _, dec2 = run(Filters(source="all", annotated="yes"), rs)
    assert reasons(dec2, "GCA_978021825.2") == "not_annotated"
    sel, dec = run(Filters(source="all", annotated="no"), rs)
    assert "GCF_000326865.2" not in sel and reasons(dec, "GCF_000326865.2") == "annotated"


def test_species_include_exclude_and_fuzzy():
    # names match whole leading words, case-insensitive: a genus selects its species, a species its subspecies
    sel, dec = run(Filters(source="all", species=["ridgeia piscesae", "Hirudo"]))
    rs = recs()
    assert {x["genus"] for x in rs if x["accession"] in sel} == {"Ridgeia", "Hirudo"}
    sel, _ = run(Filters(source="all", species=["Hirud"]))
    assert not sel                                  # no partial words without --fuzzy-names
    sel, _ = run(Filters(source="all", species=["irudo medic"], fuzzy_names=True))
    assert {x["species"] for x in rs if x["accession"] in sel} == {"Hirudo medicinalis"}
    sel, dec = run(Filters(source="all", exclude_species=["Ridgeia piscesae"]))
    assert not any(x["species"] == "Ridgeia piscesae" for x in recs() if x["accession"] in sel)
    assert any("species:excluded(ridgeia piscesae)" in reasons(dec, a) for a in dec)


def test_species_file_input(tmp_path):
    f = tmp_path / "sp.txt"
    f.write_text("# list\nRidgeia piscesae\n\nWhitmania pigra  # leech\n")
    assert dlcore.read_list("@" + str(f)) == ["Ridgeia piscesae", "Whitmania pigra"]


def test_taxid_include_ancestor_and_exclude():
    rs = recs()
    hir = next(x for x in rs if x["genus"] == "Hirudo")
    genus_taxid = next(t for t, v in TAX.items() if v.get("genus") == "Hirudo" and v["rank_derived"] == "genus") \
        if any(v["rank_derived"] == "genus" and v.get("genus") == "Hirudo" for v in TAX.values()) else None
    anc = hir["ancestors"][-1]                     # the direct parent (genus Hirudo or a subgenus)
    sel, _ = run(Filters(source="all", taxids=[anc]), rs)
    assert hir["accession"] in sel and all(anc in x["ancestors"] or x["tax_id"] == anc
                                           for x in rs if x["accession"] in sel)
    sel, dec = run(Filters(source="all", exclude_taxids=[anc]), rs)
    assert hir["accession"] not in sel and reasons(dec, hir["accession"]) == f"taxid:excluded({anc})"
    sel, _ = run(Filters(source="all", taxids=[hir["tax_id"]]), rs)
    assert hir["accession"] in sel
    del genus_taxid


def test_exclude_list_removes_twin_and_all_versions():
    sel, dec = run(Filters(source="all", versions="all", exclude_accessions=["GCA_000326865.1", "GCA_978021825"]))
    assert not {"GCA_000326865.1", "GCF_000326865.2", "GCF_000326865.1", "GCA_978021825.1",
                "GCA_978021825.2"} & sel
    assert reasons(dec, "GCF_000326865.2") == "exclude_list:GCA_000326865.1"
    assert dec["GCF_000326865.2"]["stage"] == "exclude"


# ---------------------------------------------------------------- pairing
def test_prefer_refseq_and_prefer_genbank():
    sel, dec = run(Filters(source="prefer-refseq"))
    assert "GCF_000326865.2" in sel and "GCA_000326865.1" not in sel
    assert reasons(dec, "GCA_000326865.1") == "pair:refseq_preferred(GCF_000326865.2)"
    assert dec["GCA_000326865.1"]["stage"] == "pair"
    sel, dec = run(Filters(source="prefer-genbank"))
    assert "GCA_000326865.1" in sel and "GCF_000326865.2" not in sel


def test_twin_failing_filters_keeps_other_member():
    # a filter removes the GCF; its GCA twin then stays and the note says why
    gcf, gca = rep("GCF_000326865.2"), rep("GCA_000326865.1")
    gcf["assembly_stats"]["contig_n50"] = 10
    sel, dec = run(Filters(source="prefer-refseq", min_contig_n50=1000), recs([gcf, gca]))
    assert "GCA_000326865.1" in sel
    assert "twin_GCF_000326865.2_not_eligible" in dec["GCA_000326865.1"]["notes"]


# ---------------------------------------------------------------- ranking and caps
def test_best_per_species_matches_inventory_representative():
    rs = [r for r in recs() if r["status"] == "current"]
    sel, dec = run(Filters(source="all", max_per_species=1), rs)
    by_sp = {}
    for r in rs:
        by_sp.setdefault(r["species"], []).append(r)
    assert len(sel) == len(by_sp)
    for sp, group in by_sp.items():
        best = next(r for r in group if r["accession"] in sel)
        inv_best = core.representative([r["row"] for r in group])
        assert dlcore.rank_key(best)[:6] == dlcore.rank_key(
            next(r for r in group if r["row"] is inv_best))[:6], sp
        for r in group:
            if r is not best:
                assert dec[r["accession"]]["stage"] == "cap"
                assert f"best={best['accession']}" in reasons(dec, r["accession"])


def test_rank_order_reference_level_n50():
    a, b, c = rep("GCA_978021825.2"), rep("GCA_034190875.2"), rep("GCA_055472225.1")
    for x, lvl, n50, ref in ((a, "Scaffold", 9e6, None), (b, "Chromosome", 1e5, None), (c, "Chromosome", 2e5, None)):
        x["organism"] = {"tax_id": 1, "organism_name": "Testus testus"}
        x["assembly_info"]["assembly_level"] = lvl
        x["assembly_info"].pop("refseq_category", None)
        x["assembly_info"].pop("assembly_type", None)
        x["assembly_stats"]["contig_n50"] = n50
        x["assembly_stats"]["total_sequence_length"] = 5e8
    rs = recs([a, b, c])
    _, dec = run(Filters(source="all"), rs)
    assert [dec[x]["rank"] for x in ("GCA_055472225.1", "GCA_034190875.2", "GCA_978021825.2")] == [1, 2, 3]
    a["assembly_info"]["refseq_category"] = "reference genome"    # reference beats level and N50
    _, dec = run(Filters(source="all"), recs([a, b, c]))
    assert dec["GCA_978021825.2"]["rank"] == 1
    assert dlcore.rank_text(recs([a])[0]).startswith("nuclear=1;primary=1;reference=1;level=Scaffold")


def test_max_per_species_and_genus_round_robin():
    rs = [r for r in recs() if r["status"] == "current"]
    sel, dec = run(Filters(source="all", max_per_species=2), rs)
    assert sum(1 for r in rs if r["accession"] in sel and r["species"] == "Ridgeia piscesae") == 2
    sel, dec = run(Filters(source="all", max_per_genus=3), rs)
    harm = [r for r in rs if r["genus"] == "Harmothoe"]
    kept = [r for r in harm if r["accession"] in sel]
    assert len(kept) == 3
    # round robin: 3 different species before any second assembly of one species
    assert len({r["species"] for r in kept}) == min(3, len({r["species"] for r in harm}))
    assert any(reasons(dec, r["accession"]) == "genus_cap:Harmothoe>3" for r in harm)
    with pytest.raises(UsageError):
        Filters(max_per_genus=0)


# ---------------------------------------------------------------- inventory filters
INV = {
    "GCA_978021825.2": {"Assembly Accession": "GCA_978021825.2", "data_types_derived": "HiFi+Hi-C+RNA-seq",
                        "mito_source_derived": "same sample: in assembly", "mito_accession": "OZ000001.1",
                        "HiFi_Gb": "35.2"},
    "GCA_034190875.2": {"Assembly Accession": "GCA_034190875.2", "data_types_derived": "HiFi",
                        "mito_source_derived": "SUBSTITUTE (same name)", "mito_accession": "MN000001.1",
                        "HiFi_Gb": ""},
}


def test_require_data_same_sample_mito_where():
    rs = recs([rep("GCA_978021825.2"), rep("GCA_034190875.2"), rep("GCA_055472225.1")], INV)
    sel, dec = run(Filters(source="all", require_data=["HiFi", "hi-c"]), rs)
    assert sel == {"GCA_978021825.2"} and reasons(dec, "GCA_034190875.2") == "data:no_hi-c"
    assert reasons(dec, "GCA_055472225.1") == "inventory:accession_not_in_inventory"
    sel, dec = run(Filters(source="all", same_sample_mito=True), rs)
    assert sel == {"GCA_978021825.2"} and reasons(dec, "GCA_034190875.2") == "mito:no_same_sample_mitogenome"
    sel, dec = run(Filters(source="all", where=["HiFi_Gb>=30"]), rs)
    assert sel == {"GCA_978021825.2"} and reasons(dec, "GCA_034190875.2") == "missing:HiFi_Gb"
    sel, _ = run(Filters(source="all", where=["HiFi_Gb>=30"], if_missing="keep"), rs)
    assert sel == {"GCA_978021825.2", "GCA_034190875.2"}
    sel, _ = run(Filters(source="all", where=["data_types_derived~hi-?c", "mito_accession!=x"]), rs)
    assert sel == {"GCA_978021825.2"}
    with pytest.raises(UsageError):
        run(Filters(source="all", where=["nocol=1"]), rs)
    with pytest.raises(UsageError):
        Filters(where=["HiFi_Gb>=lots"])


def test_read_inventory_strips_tsv_safe_quote(tmp_path):
    f = tmp_path / "x_assemblies.tsv"
    f.write_text("Assembly Accession\tOrganism Name\tnote\nGCA_978021825.2\tA b\t'=1+1\n", encoding="utf-8")
    inv = dlcore.read_inventory(str(f))
    assert inv["GCA_978021825.2"]["note"] == "=1+1"
    f.write_text("acc\nGCA_1\n")
    with pytest.raises(UsageError):
        dlcore.read_inventory(str(f))


# ---------------------------------------------------------------- manifest / incremental
def _entry(acc, fmts=("genome",), status="complete", absent=()):
    return {"accession": acc, "version": dlcore.split_acc(acc)[2], "status": status,
            "files": [{"format": f, "path": f"{acc}.{f}", "md5": "x"} for f in fmts], "formats_absent": list(absent)}


def test_plan_update_actions():
    rs = {r["accession"]: r for r in recs()}
    sel = [rs["GCA_978021825.2"], rs["GCA_034190875.2"], rs["GCA_903813345.2"], rs["GCA_025642075.2"],
           rs["GCA_001703475.2"]]
    man = {e["accession"]: e for e in (_entry("GCA_978021825.2", ("genome", "gff3")), _entry("GCA_034190875.1"),
                                       _entry("GCA_903813345.2", ("genome",)),
                                       _entry("GCA_025642075.2", ("genome",), absent=("gff3",)))}
    todo, rows = dlcore.plan_update(sel, man, ["genome", "gff3"])
    act = {r["accession"]: r["action"] for r in rows}
    assert act == {"GCA_978021825.2": "unchanged", "GCA_034190875.2": "updated", "GCA_903813345.2": "incomplete",
                   "GCA_025642075.2": "unchanged", "GCA_001703475.2": "new"}
    assert {r["accession"] for r, _ in todo} == {"GCA_034190875.2", "GCA_903813345.2", "GCA_001703475.2"}
    # a deleted / damaged local file makes the entry incomplete again
    todo, rows = dlcore.plan_update(sel[:1], man, ["genome", "gff3"], file_ok=lambda p, m: "gff3" not in p)
    assert rows[0]["action"] == "incomplete" and "gff3" in rows[0]["detail"]


def test_classify_gone():
    rs = {r["accession"]: r for r in recs()}
    man = {e["accession"]: e for e in (
        _entry("GCA_034190875.1"),       # newer version selected -> superseded
        _entry("GCA_978021845.1"),       # status previous, not selected -> replaced
        _entry("GCA_999999995.1"),       # NCBI no longer returns it
        _entry("GCA_055472225.1"),       # current but filtered out now
        _entry("GCA_978021825.2"))}      # selected, same version
    sel = [rs["GCA_034190875.2"], rs["GCA_978021825.2"]]
    rows = dlcore.classify_gone(man, sel, list(rs.values()), {"GCA_999999995.1": None})
    act = {r["accession"]: r["action"] for r in rows}
    assert act == {"GCA_034190875.1": "superseded", "GCA_978021845.1": "replaced",
                   "GCA_999999995.1": "suppressed_or_withdrawn", "GCA_055472225.1": "no_longer_selected"}
    assert "current=GCA_978021845.2" in next(r for r in rows if r["action"] == "replaced")["detail"]


# ---------------------------------------------------------------- package files
def test_classify_member_and_names():
    acc = "GCF_000864765.1"
    d = f"ncbi_dataset/data/{acc}/"
    assert dlcore.classify_member(d + f"{acc}_ViralProj15476_genomic.fna") == "genome"
    assert dlcore.classify_member(d + "cds_from_genomic.fna") == "cds"
    assert dlcore.classify_member(d + "rna.fna") == "rna"
    assert dlcore.classify_member(d + "genomic.gff") == "gff3"
    assert dlcore.classify_member(d + "genomic.gtf") == "gtf"
    assert dlcore.classify_member(d + "genomic.gbff") == "gbff"
    assert dlcore.classify_member(d + "protein.faa") == "protein"
    assert dlcore.classify_member(d + "sequence_report.jsonl") == "seq-report"
    assert dlcore.classify_member("ncbi_dataset/data/assembly_data_report.jsonl") == "summary"
    assert dlcore.classify_member("ncbi_dataset/data/dataset_catalog.json") is None
    assert dlcore.classify_member("README.md") is None
    rec = {"accession": acc, "species": "Testus testus", "organism": "Testus testus x"}
    assert dlcore.target_name(rec, "gff3", d + "genomic.gff", "accession") == f"{acc}_genomic.gff3"
    assert dlcore.target_name(rec, "genome", d + "x.fna", "species") == f"Testus_testus_{acc}_genomic.fna"
    assert dlcore.target_name(rec, "gff3", d + "genomic.gff", "legacy") == f"{acc}_genomic.gff3"
    assert dlcore.target_name(rec, "genome", d + f"{acc}_V_genomic.fna", "legacy") == f"{acc}_V_genomic.fna"
    assert dlcore.target_dir(rec, "gff3", "by-format") == "gff3" and dlcore.target_dir(rec, "x", "flat") == ""


def test_parse_md5():
    m = dlcore.parse_md5("0123456789abcdef0123456789ABCDEF  ncbi_dataset/a b.fna\nbad line\n")
    assert m == {"ncbi_dataset/a b.fna": "0123456789abcdef0123456789abcdef"}


ACC = "GCF_000864765.1"


def make_zip(path, acc=ACC, corrupt=False, formats=("genome", "gff3")):
    files = {"ncbi_dataset/data/assembly_data_report.jsonl":
             json.dumps({"accession": acc}).encode() + b"\n" + json.dumps({"accession": "GCA_1.1"}).encode() + b"\n"}
    if "genome" in formats:
        files[f"ncbi_dataset/data/{acc}/{acc}_V_genomic.fna"] = b">s\nACGT\n"
    if "gff3" in formats:
        files[f"ncbi_dataset/data/{acc}/genomic.gff"] = b"##gff-version 3\n"
    md5 = "".join(f"{hashlib.md5(b).hexdigest()}  {n}\n" for n, b in files.items())
    if corrupt:
        files[f"ncbi_dataset/data/{acc}/genomic.gff"] = b"tampered\n"
    with zipfile.ZipFile(path, "w") as z:
        for n, b in files.items():
            z.writestr(n, b)
        z.writestr("md5sum.txt", md5)
        z.writestr("README.md", "x")


class A:
    formats = ["genome", "gff3", "protein", "summary"]
    layout, rename, gzip = "flat", "accession", False


def test_collect_verifies_md5_and_reports_absent(tmp_path):
    z = tmp_path / "p.zip"
    make_zip(z)
    rec = {"accession": ACC, "species": "T t", "organism": "T t"}
    src = gd.ZipSource(z)
    files, absent = gd.collect(src, rec, A, tmp_path / "o")
    assert absent == ["protein"]
    assert sorted(f["format"] for f in files) == ["genome", "gff3", "summary"]
    assert (tmp_path / "o" / f"{ACC}_genomic.fna").read_bytes() == b">s\nACGT\n"
    # the batch summary is cut down to this assembly's line
    assert json.loads((tmp_path / "o" / f"{ACC}_assembly_data_report.jsonl").read_text()) == {"accession": ACC}


def test_collect_md5_mismatch_leaves_nothing(tmp_path):
    z = tmp_path / "p.zip"
    make_zip(z, corrupt=True)
    rec = {"accession": ACC, "species": "T t", "organism": "T t"}
    with pytest.raises(RuntimeError, match="md5 mismatch"):
        gd.collect(gd.ZipSource(z), rec, A, tmp_path / "o")
    assert not [p for p in (tmp_path / "o").rglob("*") if p.is_file()]


def test_collect_gzip_by_format(tmp_path):
    import gzip as gz
    z = tmp_path / "p.zip"
    make_zip(z)

    class B(A):
        gzip, layout = True, "by-format"
    files, _ = gd.collect(gd.ZipSource(z), {"accession": ACC, "species": "T t", "organism": "T t"}, B, tmp_path / "o")
    p = tmp_path / "o" / "genome" / f"{ACC}_genomic.fna.gz"
    assert gz.open(p).read() == b">s\nACGT\n"
    assert all(f["path"].endswith(".gz") for f in files)


def test_safe_extract_refuses_zip_slip(tmp_path):
    z = tmp_path / "evil.zip"
    with zipfile.ZipFile(z, "w") as zf:
        zf.writestr("../evil.txt", "x")
    with pytest.raises(RuntimeError, match="unsafe"):
        gd.safe_extract(z, tmp_path / "x")
    assert not (tmp_path / "evil.txt").exists()


# ---------------------------------------------------------------- CLI, direct policy, end to end
def test_child_env_and_opener_have_no_proxy(monkeypatch):
    monkeypatch.setenv("HTTPS_PROXY", "http://127.0.0.1:7890")
    monkeypatch.setenv("all_proxy", "socks5://127.0.0.1:7890")
    env = gd.child_env(False)
    assert not any(k in env for k in ("HTTPS_PROXY", "all_proxy")) and env["NO_PROXY"] == "*"
    assert gd.child_env(True)["HTTPS_PROXY"]
    import urllib.request as ur
    # the default opener would route through the env proxy; ours has no proxy handler at all
    assert [h for h in ur.build_opener().handlers if isinstance(h, ur.ProxyHandler) and h.proxies]
    assert not [h for h in gd.make_opener(False).handlers if isinstance(h, ur.ProxyHandler) and h.proxies]


def test_usage_errors_exit_2(tmp_path):
    assert gd.main(["-o", str(tmp_path / "o")]) == 2
    assert gd.main(["-t", "Annelida", "--accessions", "GCA_1.1", "-o", str(tmp_path / "o")]) == 2
    assert gd.main(["-t", "Annelida", "--require-data", "HiFi", "-o", str(tmp_path / "o")]) == 2
    assert gd.main(["-t", "Annelida", "--include", "vcf", "-o", str(tmp_path / "o")]) == 2
    assert gd.main(["--accessions", "GCA_1.1", "--mito", "fasta", "-o", str(tmp_path / "o")]) == 2


def test_legacy_mode_arguments():
    p = gd.build_parser()
    a = gd.normalise_args(p.parse_args(["-i", "x", "-o", "o", "--mode", "all", "--include", "genome,gbff,gff",
                                        "--max_tasks", "4", "-kfs", "--auto_retry", "--max_auto_retries", "2"]))
    assert a.formats == ["genome", "gbff", "gff3"] and a.threads == 4 and a.layout == "by-assembly"
    assert a.rename == "legacy" and a.retries == 5 and a.keep_work and a.stage_extract
    assert a.source == "all" and a.versions == "all"
    a = gd.normalise_args(p.parse_args(["-i", "x", "-o", "o", "--mode", "only_download"]))
    assert a.stage_download and not a.stage_collect
    a = gd.normalise_args(p.parse_args(["-i", "x", "-o", "o", "--mode", "only_collect"]))
    assert not a.stage_download and a.stage_collect and not a.stage_extract
    a = gd.normalise_args(p.parse_args(["-t", "Annelida", "-o", "o"]))
    assert a.source == "prefer-refseq" and a.versions == "latest" and a.rename == "accession"


@pytest.fixture
def offline(monkeypatch, tmp_path):
    """Metadata from the fixture; 'downloads' build a package zip locally."""
    state = {"reports": [rep("GCA_978021825.2"), rep("GCA_034190875.2")], "downloads": 0}
    monkeypatch.setattr(gd, "fetch_accession_reports",
                        lambda cl, accs, all_versions=True: [r for r in state["reports"] if r["accession"] in accs])
    monkeypatch.setattr(gd, "fetch_taxonomy", lambda cl, taxids, f: TAX)

    def fake_download(opener, url, dest, api_key, timeout=120):
        acc = url.split("/genome/accession/")[1].split("/")[0]
        state["downloads"] += 1
        make_zip(dest, acc)
    monkeypatch.setattr(gd, "download_url", fake_download)
    return state


def test_end_to_end_dry_run_then_download_then_rerun(offline, tmp_path):
    out = tmp_path / "o"
    args = ["--accessions", "GCA_978021825.2,GCA_034190875.2,GCA_000000001.1", "-o", str(out), "--retry-wait", "0"]
    assert gd.main(args + ["--dry-run"]) == 1                   # one accession not found -> exit 1
    assert offline["downloads"] == 0 and not (out / "manifest.json").exists()
    rows = (out / "filter_reasons.tsv").read_text().splitlines()
    assert any("GCA_000000001.1\t" in r and "not_found" in r for r in rows)
    assert gd.main(args[:1] + ["GCA_978021825.2,GCA_034190875.2"] + args[2:]) == 0
    assert offline["downloads"] == 2
    m = json.loads((out / "manifest.json").read_text())
    assert m["entries"]["GCA_978021825.2"]["status"] == "complete" and m["current"]["GCA_978021825"] == "GCA_978021825.2"
    assert (out / "GCA_978021825.2_genomic.fna").exists() and not (out / "_work" / "GCA_978021825.2.zip").exists()
    # rerun: nothing new
    assert gd.main(args[:1] + ["GCA_978021825.2,GCA_034190875.2"] + args[2:]) == 0
    assert offline["downloads"] == 2
    rep_rows = (out / "update_report.tsv").read_text()
    assert rep_rows.count("\tunchanged\t") == 2
    # a deleted file is fetched again
    (out / "GCA_978021825.2_genomic.gff3").unlink()
    assert gd.main(args[:1] + ["GCA_978021825.2,GCA_034190875.2"] + args[2:]) == 0
    assert offline["downloads"] == 3


def test_end_to_end_new_version_supersedes_and_keeps_files(offline, tmp_path):
    out = tmp_path / "o"
    v1 = rep("GCA_034190875.2")
    v1["accession"] = "GCA_034190875.1"
    offline["reports"] = [v1]
    assert gd.main(["--accessions", "GCA_034190875.1", "-o", str(out), "--retry-wait", "0"]) == 0
    offline["reports"] = [rep("GCA_034190875.2")]
    assert gd.main(["--accessions", "GCA_034190875.2", "-o", str(out), "--retry-wait", "0"]) == 0
    m = json.loads((out / "manifest.json").read_text())
    assert m["current"]["GCA_034190875"] == "GCA_034190875.2"
    old = m["entries"]["GCA_034190875.1"]
    assert old["status"] == "superseded" and old["superseded_by"] == "GCA_034190875.2"
    assert (out / "GCA_034190875.1_genomic.fna").exists()         # kept by default
    assert "\tupdated\t" in (out / "update_report.tsv").read_text()


def test_end_to_end_md5_failure_exit_1_and_retry(offline, monkeypatch, tmp_path):
    out = tmp_path / "o"
    calls = {"n": 0}

    def flaky(opener, url, dest, api_key, timeout=120):
        calls["n"] += 1
        make_zip(dest, "GCA_978021825.2", corrupt=calls["n"] == 1)
    monkeypatch.setattr(gd, "download_url", flaky)
    assert gd.main(["--accessions", "GCA_978021825.2", "-o", str(out), "--retry-wait", "0"]) == 0
    assert calls["n"] == 2                                          # corrupt package refetched
    monkeypatch.setattr(gd, "download_url", lambda *a, **k: make_zip(a[2], "GCA_978021825.2", corrupt=True))
    out2 = tmp_path / "o2"
    assert gd.main(["--accessions", "GCA_978021825.2", "-o", str(out2), "--retries", "2", "--retry-wait", "0"]) == 1
    m = json.loads((out2 / "manifest.json").read_text())
    assert m["entries"]["GCA_978021825.2"]["status"] == "incomplete"
    assert json.loads((out2 / "run_summary.json").read_text())["failed"] == ["GCA_978021825.2"]


def test_download_url_decodes_gzip_content_encoding(tmp_path):
    import gzip as gz

    class Resp(io.BytesIO):
        def __init__(self, body, enc):
            super().__init__(body)
            self.headers = {"Content-Encoding": enc} if enc else {}

        def __exit__(self, *a):
            return False

    class Opener:
        def __init__(self, body, enc):
            self.body, self.enc = body, enc

        def open(self, req, timeout=None):
            assert "api-key" in {k.lower() for k in req.headers}
            return Resp(self.body, self.enc)
    gd.download_url(Opener(gz.compress(b">s\nACGT\n"), "gzip"), "https://x/y", tmp_path / "a.fna", "KEY")
    assert (tmp_path / "a.fna").read_bytes() == b">s\nACGT\n"
    gd.download_url(Opener(b"PK\x03\x04raw", None), "https://x/y", tmp_path / "b.zip", "KEY")
    assert (tmp_path / "b.zip").read_bytes() == b"PK\x03\x04raw" and not (tmp_path / "b.zip.part").exists()
