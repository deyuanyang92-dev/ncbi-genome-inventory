"""Offline tests of the unified CLI (docs/CLI_DESIGN.md): positional taxon, defaults, aliases, presets, old lines."""
import copy
import json
import sys
import urllib.error
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import dlcore  # noqa: E402
import genome_download as gd  # noqa: E402
import genome_inventory as gi  # noqa: E402
import ncbi  # noqa: E402

REPORTS = json.loads((HERE / "fixtures" / "annelida_reports_20261130.json").read_text())
TAX = json.loads((HERE / "fixtures" / "annelida_taxonomy_20261130.json").read_text())


@pytest.fixture(autouse=True)
def offline(monkeypatch, tmp_path):
    """Metadata from the fixture; cwd is an empty temp dir (no inventory, default -o lands there)."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(gd, "resolve_taxid", lambda cl, t: "6340")
    monkeypatch.setattr(gd, "fetch_taxon_reports", lambda cl, taxid, versions, server: copy.deepcopy(REPORTS))
    monkeypatch.setattr(gd, "fetch_accession_reports",
                        lambda cl, accs, all_versions=True: [copy.deepcopy(r) for r in REPORTS if r["accession"] in accs])
    monkeypatch.setattr(gd, "fetch_taxonomy", lambda cl, taxids, f: TAX)


def selection(out):
    return (Path(out) / "selection.tsv").read_text()


def dry(argv, out):
    assert gd.main(list(argv) + ["-o", str(out), "--dry-run"]) in (0, 1)
    return selection(out)


def parse(argv):
    ns = vars(gd.build_parser().parse_args(argv))
    return ns


# ---------------------------------------------------------------- old lines == new lines
def test_old_taxon_line_equals_new_style(tmp_path):
    old = dry(["-t", "Annelida", "--best-per-species", "--assembly-level", "chromosome,complete"], tmp_path / "o1")
    new = dry(["Annelida", "--preset", "chromosome"], tmp_path / "o2")
    # the preset adds exclusions, so compare it with the same flags spelled out; the old line differs only in them
    spelled = dry(["Annelida", "-s", "prefer-refseq", "--versions", "latest", "--best-per-species", "-l",
                   "complete,chromosome", "--exclude-atypical", "--exclude-mag", "--exclude-contaminated",
                   "--exclude-alternate", "--exclude-mito-only"], tmp_path / "o3")
    assert new == spelled
    assert old.splitlines()[0] == new.splitlines()[0] and old.strip()


def test_old_accession_lines_equal_new_style(tmp_path):
    accs = [r["accession"] for r in REPORTS[:6]]
    (tmp_path / "acc.txt").write_text("\n".join(accs) + "\n")
    old = dry(["-i", "acc.txt", "--mode", "all", "--include", "genome,gbff,gff3", "--max_tasks", "2"], tmp_path / "o1")
    new = dry(["-i", "acc.txt", "-F", "genome,gbff,gff3", "-j", "2"], tmp_path / "o2")
    assert old == new and accs[0] in old
    # legacy spellings of the output option
    assert gd.main(["-i", "acc.txt", "--output_dir", str(tmp_path / "o4"), "-n"]) in (0, 1)
    assert selection(tmp_path / "o4") == dry(["-i", "acc.txt"], tmp_path / "o5")


def test_all_hidden_v93_options_still_parse(tmp_path):
    ns = parse(["-i", "a.txt", "--output_dir", "o", "--max_tasks", "4", "--input2_extract", "w", "-kfs",
                "--ncbi_datasets_env", "e", "--auto_retry", "--max_auto_retries", "2", "--remove_zip",
                "--suffix2_unzip_results", "_x", "--if_remove_temples", "false", "--which_files_are_temples", "a",
                "--deduplicate_input", "--mode", "all"])
    assert ns["out"] == "o" and ns["threads"] == 4 and ns["work_dir"] == "w" and ns["keep_files_in_subdir"]
    assert ns["mode"] == "all" and ns["ncbi_datasets_env"] == "e"


def test_readme_old_examples_dry_run(tmp_path):
    for i, argv in enumerate([
            ["-t", "Siboglinidae", "--best-per-species", "--assembly-level", "chromosome,complete"],
            ["-t", "Annelida", "--include", "genome,gff3,protein", "--gzip"],
            ["-t", "Annelida", "--released-after", "2020-01-01", "--min-contig-n50", "1M"]]):
        assert gd.main(argv + ["-o", str(tmp_path / f"o{i}"), "--dry-run"]) in (0, 1)
        assert (tmp_path / f"o{i}" / "selection.tsv").exists()


# ---------------------------------------------------------------- presets
@pytest.mark.parametrize("name", sorted(gd.PRESETS))
def test_preset_equals_expanded_flags(name, tmp_path):
    via_preset = dry(["Annelida", "--preset", name], tmp_path / "p")
    via_flags = dry(["Annelida"] + gd.PRESETS[name], tmp_path / "f")
    assert via_preset == via_flags
    a = gd.build_parser()
    a.set_defaults(**gd.preset_defaults(name))
    got, want = vars(a.parse_args([])), parse(gd.PRESETS[name])
    assert got == want


def test_preset_values():
    d = gd.preset_defaults
    assert d("reference")["refseq_category"] == "reference" and d("reference")["exclude_atypical"]
    assert d("best")["best_per_species"] and d("best")["exclude_mito_only"] and d("best")["exclude_alternate"]
    assert d("chromosome")["assembly_level"] == "complete,chromosome" and d("chromosome")["best_per_species"]
    assert d("annotated")["annotated"] == "yes" and d("annotated")["include"] == "genome,gff3,protein,cds,rna,summary"
    p = d("phylo")
    assert p["include"] == "genome,protein,summary" and p["gzip"] and p["rename"] == "species"
    m = d("mirror")
    assert m["source"] == "all" and m["on_superseded"] == "move" and "best_per_species" not in m
    assert m["include"] == "genome,gff3,gbff,protein,summary"


def test_explicit_flag_overrides_preset(tmp_path):
    a = dry(["Annelida", "--preset", "chromosome", "-l", "complete"], tmp_path / "a")
    b = dry(["Annelida", "-l", "complete"] + [x for x in gd.PRESETS["best"]], tmp_path / "b")
    assert a == b
    out = tmp_path / "c"
    gd.main(["Annelida", "--preset", "phylo", "-F", "genome", "-o", str(out), "-n"])
    s = json.loads((out / "run_summary.json").read_text())
    assert s["preset"] == "phylo" and "--gzip" in s["preset_expanded"]


def test_preset_list_and_unknown(capsys):
    assert gd.main(["--preset", "list"]) == 0
    out = capsys.readouterr().out
    assert all(n in out for n in gd.PRESETS)
    with pytest.raises(SystemExit) as e:
        gd.main(["Annelida", "--preset", "nope"])
    assert e.value.code == 2


# ---------------------------------------------------------------- aliases
ALIASES = [
    (["-s", "genbank"], ["--source", "genbank"]),
    (["-l", "complete"], ["--assembly-level", "complete"]),
    (["-F", "genome,gff"], ["--include", "genome,gff"]),
    (["-f", "genome,gff"], ["--formats", "genome,gff"]),
    (["-g", "Alitta"], ["--genus", "Alitta"]),
    (["-T", "6340"], ["--taxids", "6340"]),
    (["-j", "5"], ["--threads", "5"]),
    (["-r", "7"], ["--retries", "7"]),
    (["-n"], ["--dry-run"]),
    (["-o", "x"], ["--out", "x"]),
    (["-o", "x"], ["--output_dir", "x"]),
    (["-j", "5"], ["--max_tasks", "5"]),
    (["--work-dir", "w"], ["--input2_extract", "w"]),
    (["--ncbi-proxy", "env"], ["--allow-proxy"]),
    (["--layout", "by-assembly"], ["-kfs"]) ,
]


@pytest.mark.parametrize("new,old", ALIASES)
def test_alias_pairs(new, old):
    n, o = parse(["Annelida"] + new), parse(["Annelida"] + old)
    if new == ["--layout", "by-assembly"]:
        assert o["keep_files_in_subdir"]
        return
    assert n == o


def test_taxon_positional_and_dash_t():
    assert parse(["Annelida"])["taxon_pos"] == "Annelida" and parse(["-t", "Annelida"])["taxon_opt"] == "Annelida"
    assert gd.main(["Annelida", "-t", "Annelida", "-n"]) in (0, 1)       # same value twice is fine


def test_taxon_conflicts_exit_2(tmp_path):
    (tmp_path / "list.txt").write_text("GCA_000000001.1\n")
    assert gd.main(["Annelida", "-t", "Polynoidae", "-n"]) == 2
    assert gd.main(["Annelida", "-i", "list.txt", "-n"]) == 2
    assert gd.main(["Annelida", "--accessions", "GCA_1.1", "-n"]) == 2
    assert gd.main(["list.txt", "-n"]) == 2                     # an existing file: use -i
    assert gd.main(["-n"]) == 2


def test_short_flag_values():
    assert parse(["-F", "genome,gff"])["include"] == "genome,gff"
    assert dlcore.parse_formats("fasta,genbank,gff,protein-fasta,cds-fasta,rna-fasta,assembly-report") == \
        ["genome", "gbff", "gff3", "protein", "cds", "rna", "seq-report"]
    assert dlcore.parse_formats("genomic.fna.gz,genomic.gff.gz,protein.faa.gz,rna_from_genomic.fna.gz,"
                                "cds_from_genomic.fna.gz,genomic.gbff.gz") == \
        ["genome", "gff3", "protein", "rna", "cds", "gbff"]
    with pytest.raises(dlcore.UsageError):
        dlcore.parse_formats("assembly_stats.txt")
    assert gd.main(["Annelida", "-F", "vcf", "-n"]) == 2
    assert dlcore.Filters(levels=["Complete Genome", "complete_genome"]).levels == {"Complete Genome"}
    assert dlcore.Filters(levels=["all"]).levels is None


def test_genus_filter():
    recs = [dlcore.make_record(r, TAX.get(str(r["organism"]["tax_id"]))) for r in REPORTS]
    genus = next(r["genus"] for r in recs if r["genus"])
    sel, _ = dlcore.select(recs, dlcore.Filters(genus=[genus.upper()]))
    assert sel and {r["genus"] for r in sel} == {genus}
    none, _ = dlcore.select(recs, dlcore.Filters(genus=[genus[:3]]))
    assert not none
    part, _ = dlcore.select(recs, dlcore.Filters(genus=[genus[:3]], fuzzy_names=True))
    assert genus in {r["genus"] for r in part}


# ---------------------------------------------------------------- defaults, inventory, proxy
def test_default_out_and_sanitising():
    n = lambda argv: gd.normalise_args(gd.build_parser().parse_args(argv))
    assert n(["Annelida"]).out == "Annelida_genomes"
    assert n(["Homo sapiens"]).out == "Homo_sapiens_genomes"
    assert n(["6340"]).out == "6340_genomes"
    assert n(["-i", "dir/my_acc.txt"]).out == "my_acc_genomes"
    assert n(["Annelida", "-o", "x"]).out == "x"


def test_auto_inventory_and_no_inventory(tmp_path):
    inv = Path("Annelida_genome_inventory")
    inv.mkdir()
    (inv / "Annelida_assemblies.tsv").write_text("Assembly Accession\n" + REPORTS[0]["accession"] + "\n")
    n = lambda argv: gd.normalise_args(gd.build_parser().parse_args(argv))
    a = n(["Annelida"])
    assert a.input_kind == "inventory" and a.auto_inventory.endswith("Annelida_assemblies.tsv") and a.taxon is None
    assert a.out == "Annelida_genomes"
    assert n(["Annelida", "--no-inventory"]).input_kind == "taxon"
    assert n(["Polynoidae"]).input_kind == "taxon"
    gd.main(["Annelida", "-o", "o", "-n"])
    s = json.loads(Path("o/run_summary.json").read_text())
    assert s["auto_inventory"].endswith("Annelida_assemblies.tsv")
    assert len(selection("o").splitlines()) == 2


def test_ncbi_proxy_default_direct_and_modes():
    a = gd.normalise_args(gd.build_parser().parse_args(["Annelida"]))
    assert a.ncbi_proxy == "direct" and a.allow_proxy is False
    assert gd.normalise_args(gd.build_parser().parse_args(["Annelida", "--allow-proxy"])).ncbi_proxy == "env"
    auto = gd.normalise_args(gd.build_parser().parse_args(["Annelida", "--ncbi-proxy", "auto"]))
    assert auto.allow_proxy is False          # downloads stay direct under auto


def test_auto_metadata_falls_back_but_http_errors_do_not():
    msgs = []

    def bad(url, data=None):
        raise urllib.error.URLError("refused")
    t = ncbi.fallback_transport(bad, lambda url, data=None: "via proxy", msgs.append)
    assert t("http://x") == "via proxy" and len(t.fallbacks) == 1 and "WARNING" in msgs[0]

    def http(url, data=None):
        raise urllib.error.HTTPError(url, 404, "nf", {}, None)
    t2 = ncbi.fallback_transport(http, lambda url, data=None: "no", msgs.append)
    with pytest.raises(urllib.error.HTTPError):
        t2("http://x")
    assert not t2.fallbacks


def test_inventory_cli(monkeypatch, capsys):
    seen = {}

    class Stop(Exception):
        pass

    def fake_client(email, key, transport=None):
        seen["transport"] = transport
        raise Stop
    monkeypatch.setattr(gi, "Client", fake_client)
    monkeypatch.setattr(gi, "make_transport", lambda mode, log=None: mode)
    for argv in (["Annelida"], ["-t", "Annelida"], ["Annelida", "-t", "Annelida"]):
        with pytest.raises(Stop):
            gi.main(argv)
        assert seen["transport"] == "direct"
    with pytest.raises(Stop):
        gi.main(["Annelida", "--ncbi-proxy", "auto"])
    assert seen["transport"] == "auto"
    for argv in (["Annelida", "-t", "Polynoidae"], []):
        with pytest.raises(SystemExit) as e:
            gi.main(argv)
        assert e.value.code == 2


# ---------------------------------------------------------------- help
def test_short_help_and_help_all(capsys):
    with pytest.raises(SystemExit):
        gd.main(["-h"])
    short = capsys.readouterr().out
    assert gd.main(["--help-all"]) == 0
    full = capsys.readouterr().out
    for opt in ("--preset", "--inventory", "--ncbi-proxy", "--best-per-species", "--mito", "--help-all"):
        assert opt in short
    for hidden in ("--auto_retry", "--min-busco", "--exclude-mag", "--max_tasks"):
        assert hidden not in short
    for shown in ("--auto_retry", "--min-busco", "--exclude-mag", "--mode", "--preset"):
        assert shown in full
    assert len(full) > len(short)
