<p align="center">
  <img src="docs/images/logo.svg" width="104" alt="ncbi-genome-inventory logo">
</p>

<h1 align="center">ncbi-genome-inventory</h1>

<p align="center">
  <b>One command to inventory every NCBI whole-genome assembly of a taxon — with the raw data behind each assembly, the mitogenome from the same sample, the taxonomy, and the species still being sequenced.</b><br>
  Also finds mitogenomes and reference mitogenomes in bulk, downloads genomes by filter, and ships a local web interface. Python standard library only.
</p>

<p align="center">
  <img src="https://img.shields.io/badge/Python-%E2%89%A53.8-3776ab?logo=python&logoColor=white" alt="Python ≥3.8">
  <img src="https://img.shields.io/badge/dependencies-none%20(stdlib%20only)-brightgreen" alt="No third-party dependencies">
  <img src="https://img.shields.io/badge/data-NCBI%20%C2%B7%20ENA%20%C2%B7%20GoaT%20%C2%B7%20WoRMS-0b6bcb" alt="Data from NCBI, ENA, GoaT, WoRMS">
  <img src="https://img.shields.io/badge/license-not%20chosen%20yet-lightgrey" alt="No license chosen yet">
</p>

<p align="center">
  <a href="#installation"><b>Installation</b></a> ·
  <a href="#quick-start"><b>Quick start</b></a> ·
  <a href="#features">Features</a> ·
  <a href="#mitogenome-modes">Mitogenome modes</a> ·
  <a href="#download-genomes-genome_downloadpy">Download genomes</a> ·
  <a href="#output-files">Output</a> ·
  <a href="#how-it-works">How it works</a> ·
  <a href="#limitations">Limitations</a> ·
  <a href="README.zh-CN.md">中文</a>
</p>

<p align="center">
  <img src="docs/images/pipeline.svg" width="100%" alt="Workflow: a taxon name (or taxid) is queried against NCBI Datasets, Entrez/SRA, ENA, GoaT and WoRMS, then split into four branches — genome inventory, mitogenomes (mito / refs), genome download, local web UI — producing xlsx, TSV, FASTA, GenBank and manifest.json.">
</p>

Built for taxonomists and comparative genomicists who used to do this by hand: export the NCBI Datasets table, look up every BioProject in SRA, guess which reads are HiFi or Hi-C, search for a mitogenome, match names in WoRMS, and merge everything in Excel. All examples below are real output for **Annelida** (run on 2026-10-28).

![Web interface](docs/web_ui.png)

## Contents

- [Features](#features)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Usage](#usage) — command line, web interface, updating
- [What each feature gives you (Annelida examples)](#what-each-feature-gives-you-annelida-examples)
- [Mitogenome modes](#mitogenome-modes) — `mito`, `refs`
- [Download genomes (genome_download.py)](#download-genomes-genome_downloadpy)
- [Output files](#output-files)
- [How it works](#how-it-works)
- [Limitations](#limitations)
- [Testing](#testing) · [Acknowledgements](#acknowledgements)

## Features

Four groups. Items 1–9 of group A match the section numbers under "What each feature gives you".

**A. Genome inventory** (`genome_inventory.py <taxon>`)

| # | Feature | Question it answers |
|---|---|---|
| 1 | **Assembly table** with the same 41 columns as the NCBI Datasets web export | Which genomes exist for my taxon, and how good are they? |
| 2 | **Taxonomy**: NCBI lineage (phylum → species) + WoRMS accepted name | Where does each genome sit, is the name still valid? |
| 3 | **Raw data per assembly**: HiFi, CLR, ONT, Hi-C, short-read WGS, 10x, RNA-seq, Iso-Seq — run accessions and Gb | Which data were used to build this genome? |
| 4 | **Same specimen?** for linked runs, where submitters recorded it (ENA sample relations, ToLID) | Is the Hi-C / RNA-seq from the same specimen as the assembly — when that can be known? |
| 5 | **One mitogenome per assembly, same sample first**; same-name substitutes are flagged | Which mitogenome belongs to this genome? |
| 6 | **Species being sequenced** (GoaT) that have no NCBI assembly yet, with project names; an unreachable GoaT is reported as FAILED, never as 0 | What is coming next for my taxon? |
| 7 | **Three sources cross-checked** (NCBI Datasets, Entrez, GoaT) + QC sheet | Is anything missing or inconsistent? |
| 8 | **Incremental update** + change report; cached responses allow resuming | What is new since last time? |
| 9 | **Mitogenome × transcriptome pairs**: pair level 1–3, one recommended run per mitogenome | Which RNA run should go with this mitogenome as a reference? |

**B. Mitogenome modes** (`mito`, `refs`; see [Mitogenome modes](#mitogenome-modes))

| # | Feature | Question it answers |
|---|---|---|
| 10 | **`mito`**: one complete mitogenome per species with taxonomy; `--join-sra` adds public transcriptome runs (A same individual, B same species only) | Which species of this taxon have a mitogenome, and which also have RNA data? |
| 11 | **`refs`**: reference mitogenomes by species > genus > family > order > class fallback; only records annotated with all 13 protein-coding genes; prints the genetic code | Which close relative's mitogenome can seed rna2mt and similar tools? |

**C. Genome download** (`genome_download.py`; see [Download genomes](#download-genomes-genome_downloadpy))

| # | Feature | Question it answers |
|---|---|---|
| 12 | **Selection**: 7 presets (annotated, best, chromosome, mirror, phylo, reference, list) or custom filters; input can be a taxon, an inventory table or an accession list | Which assemblies are worth downloading, and why were the others excluded? (`-n` previews first) |
| 13 | **Download**: genome, GFF3, protein, optionally the same-sample mitogenome (`--mito`); multithreaded, reruns fetch only what is new, the manifest records md5 | How do I fetch the files in bulk, reproducibly? |

**D. Local web interface** (`webapp.py`)

| # | Feature | Question it answers |
|---|---|---|
| 14 | Results dashboard, table search and filter, genome download page | Do all of the above from the browser instead of command-line flags |

Standard library only (Python ≥ 3.8): no pip install, no `datasets`, `edirect` or `kingfisher` needed.

## Installation

```bash
git clone https://github.com/deyuanyang92-dev/ncbi-genome-inventory.git
cd ncbi-genome-inventory
python3 genome_inventory.py --help
```

Optional, about 3× faster NCBI queries:

```bash
export NCBI_API_KEY=your_key        # https://www.ncbi.nlm.nih.gov/account/settings/
export NCBI_EMAIL=you@example.org
```

## Quick start

```bash
python3 genome_inventory.py Annelida -o Annelida_genome_inventory
```

The log shows each step; this is the end of a real Annelida run:

```text
[13:46:05] DONE
  assemblies (rows): 251
  species/taxa: 163
  SRA runs of these taxa: 7391
  runs linked to an assembly: 3148
  mitochondrial records: 240
  QC items: 145
  GoaT species in pipeline without NCBI assembly: 368
  assemblies with linked data type: HiFi 153, CLR 8, PacBio_unknown 1, ONT 19, Hi-C 169, short_read_WGS 92, 10x_linked 17, RNA-seq 120, Iso-Seq 3, Other 3
  mitogenome per assembly: same sample: in assembly 107; same sample: same BioSample 65; SUBSTITUTE ... 44; none 35
  linked run-assembly pairs by specimen: same specimen 3148; different specimen 176; unknown 156
  -> Annelida_genome_inventory/Annelida_genome_inventory_20261028.xlsx
```

Open the `.xlsx` file; each sheet is described in [Output files](#output-files).

Time (no API key, measured): a family such as Polynoidae (27 assemblies) ≈ 5 min on the first run; a phylum
such as Annelida takes tens of minutes the first time. Re-running from the cache takes ≈ 2 s, and `--update`
takes ≈ 15–30 s when NCBI has nothing new.

## Usage

### Command line

```bash
python3 genome_inventory.py TAXON [options]
```

| Option | Meaning |
|---|---|
| `TAXON` | taxon name (`Annelida`, `Polynoidae`, `Platynereis`) or NCBI taxid (`6340`) |
| `-t, --taxon TAXON` | same as the positional TAXON |
| `-o, --out DIR` | output folder (default `<TAXON>_genome_inventory`) |
| `--taxid ID` | use this taxid when the name is ambiguous (the tool lists the candidates) |
| `--update` | check NCBI and GoaT for new assemblies; fetch raw data, mitogenomes and taxonomy only for new species/samples |
| `--refresh` | ignore the cache and refetch everything |
| `--all-versions` | also list superseded assembly versions (default: current versions only) |
| `--no-worms` | skip WoRMS name matching |
| `--no-goat` | skip GoaT (cross-check and species being sequenced) |
| `--goat-proxy auto\|direct\|env` | GoaT connection (default `auto`: direct, then the environment proxy). When GoaT cannot be reached the summary and the QC sheet say `GoaT FAILED (not checked)`, never 0 |
| `--sra-batch N` | taxa per SRA query (default 10). A batch that times out (HTTP 408) is split in halves, a failing efetch page is retried with half the page size, and finished batches are kept in `<out>/raw/sra_parts/` so a rerun resumes |
| `--email`, `--api-key` | NCBI identity (otherwise `$NCBI_EMAIL`, `$NCBI_API_KEY`) |
| `--ncbi-proxy direct\|auto\|env` | `direct` (default): proxy variables ignored; `auto`: direct first, the environment proxy only when the direct connection fails (WARNING); `env`: use `http(s)_proxy` |

```bash
python3 genome_inventory.py Polynoidae                          # one family
python3 genome_inventory.py 6340 -o Annelida_out                # by taxid
python3 genome_inventory.py Annelida -o Annelida_out --update   # later updates
```

If a step fails (network), run the same command again: finished steps are read from `<out>/raw/`.

### Web interface

```bash
python3 webapp.py --data-dir genome_inventory_results       # then open http://127.0.0.1:8765
```

1. Type a taxon, tick **update** if results already exist, press **Run** — the log appears live.
2. When it finishes (or for any existing result folder) the tables open as tabs: assemblies, species,
   mitogenomes, qc, runs, changes, goat_pipeline.
3. Type in the filter box (a family, `SUBSTITUTE`, `different specimen` …), click a header to sort, untick
   *key columns only* to see every column. Substitute mitogenomes are shown in orange.
4. Download links for the Excel and TSV files are above the tabs.

The page runs the same `genome_inventory.py`, so CLI and web results are identical. It listens on 127.0.0.1
only and checks the Host header, the Origin and a per-launch token.

### Updating

Re-run with `--update` (or tick *update* in the web page). The **Changes** sheet lists what differs from the
previous run in the same folder. Close the Excel file first; otherwise the new workbook is saved as
`..._HHMM.xlsx`.

## What each feature gives you (Annelida examples)

### 1. Assembly table — same columns as the NCBI web export

The first 41 columns of the **Assemblies** sheet have the same names and order as the table exported from the
NCBI Datasets website (`Assembly Accession` … `CheckM contamination`), so old spreadsheets and scripts keep
working. Every assembly is kept, including several assemblies of one species and alternate haplotypes.

| Assembly Accession | Organism Name | Level | Release | Size (bp) | Contig N50 | Scaffold N50 | Sequencing Tech | Submitter |
|---|---|---|---|---|---|---|---|---|
| GCA_949317995.1 | Acholoe squamosa | Chromosome | 2023-04-04 | 1,481,470,071 | 5,523,906 | 84,155,211 | PacBio,Arima2 | Wellcome Sanger Institute |
| GCA_965276055.1 | Harmothoe areolata | Chromosome | 2025-05-02 | 1,663,694,339 | 20,708,742 | 88,728,759 | PacBio,Arima | Genoscope |
| GCA_026936325.1 | Platynereis dumerilii | Scaffold | 2022-12-16 | 1,469,601,079 | 4,288,053 | 54,798,709 | PacBio RSII; Illumina HiSeq | The Platynereis Community |

Added columns include `representative_derived` (one flagged assembly per species: nuclear > primary >
RefSeq reference > level > contig N50 > newest), `assembly_content_derived` (7 Annelida "Complete Genome"
assemblies are in fact a single ~16 kb mitogenome) and `found_in_derived` (which sources list it).

### 2. Taxonomy — NCBI and WoRMS side by side

| Assembly | NCBI family | NCBI species | WoRMS accepted name | WoRMS status |
|---|---|---|---|---|
| GCA_949317995.1 | Polynoidae | Acholoe squamosa | Acholoe squamosa (AphiaID 146474) | accepted |
| GCA_963942565.1 | Magelonidae | Maea johnstoni | Magelona johnstoni (AphiaID 130269) | superseded combination |

Name conflicts like the second row are listed in QC; NCBI values are never changed.

### 3. Raw data behind each assembly

For each data type the Assemblies sheet gives `<type>_runs`, `<type>_Gb` and `<type>_accessions`, plus the
summary `data_types_derived`:

| Assembly | Species | data_types_derived | HiFi | Hi-C | RNA-seq | Linked by |
|---|---|---|---|---|---|---|
| GCA_949317995.1 | Acholoe squamosa | HiFi+Hi-C | 2 runs, 55.6 Gb (ERR10841326; ERR10841327) | 1 run, 229.2 Gb (ERR10851523) | — | sibling_project |
| GCA_982089195.1 | Melinna palmata | HiFi+Hi-C+RNA-seq | 3 runs, 127.7 Gb | 1 run, 146.5 Gb | 1 run, 16.8 Gb | sibling_project |
| GCA_033239005.1 | Lamellibrachia satsuma | ONT+short_read_WGS+RNA-seq | — | — | 9 runs, 30.8 Gb | bioproject; biosample |

Every run is classified in the **Runs** sheet, with the rule and a confidence:

| Run | Species | Instrument | Library protocol | Category | Confidence | Rule |
|---|---|---|---|---|---|---|
| ERR10841326 | Acholoe squamosa | Sequel II | PacBio - HiFi | HiFi | high | PacBio & keyword 'HiFi' |
| ERR10851523 | Acholoe squamosa | NovaSeq 6000 | Hi-C - Arima v2 | Hi-C | high | LibraryStrategy=Hi-C |
| ERR12876326 | Carpetania matritensis | PacBio RS II | — | CLR | medium | pre-HiFi instrument |
| ERR13433269 | Alentia gelatinosa | Sequel IIe | — | HiFi | low | Sequel IIe, no keyword (inferred) |

Annelida: Hi-C is linked to 169 assemblies, HiFi to 153, RNA-seq to 120, ONT to 19.

### 4. Same specimen? (bonus, where the metadata allow it)

The main answer — which raw data belong to an assembly — comes from the links in feature 3. A link through a
project does not say whether the reads come from the sequenced specimen, so `specimen_derived` adds this
**when the submitters recorded it**:

| Evidence | How reliable | Annelida pairs |
|---|---|---|
| same BioSample as the assembly | certain | 2,651 |
| ENA sample relation (`derived_from`, `same_as`, `has_part`, directly or via a common parent) | strong — recorded by the submitter | 493 |
| same ToLID | strong | 4 |
| different ToLIDs → **different specimen** | strong | 176 |
| none of the above → `unknown` | not decidable; **unknown is not "different"** | 156 |

Examples:

| Run | Type | Species | specimen_derived |
|---|---|---|---|
| ERR10841326 | HiFi | Acholoe squamosa | same specimen: BioSample relation (derived from the assembly sample) |
| ERR10851523 | Hi-C | Acholoe squamosa | same specimen: BioSample relation |
| ERR16650963 | HiFi | Melinna palmata | different specimen: ToLID wtMelPalm9 vs wtMelPalm2 |
| ERR16650975 | Hi-C | Melinna palmata | different specimen: ToLID wtMelPalm1 vs wtMelPalm2 |

Why "specimen" and not "individual": a ToLID names one specimen and its number increments per specimen, but
small or clonal organisms may be registered as **one pool of several animals under one ToLID**
([Wellcome Open Res 2024](https://doi.org/10.12688/wellcomeopenres.22949.1)). Coverage depends on the
submitter: of the 829 Annelida pairs where run and assembly have different BioSamples, 81 % could be decided
(mostly Sanger / DToL / ERGA submissions); the 156 unknown pairs come from labs that record neither ToLIDs nor
sample relations. Assemblies get `same_specimen_types_derived`, `other_specimen_types_derived` and
`specimen_unknown_types_derived`.

### 5. One mitogenome per assembly, same sample first

| Assembly | Species | mito_accession | Length (bp) | mito_source_derived | Note |
|---|---|---|---|---|---|
| GCA_949317995.1 | Acholoe squamosa | OX439053.1 | 15,641 | same sample: in assembly | |
| GCA_949316145.1 | Acholoe squamosa (alternate) | OX439053.1 | 15,641 | same sample: same BioSample | |
| GCA_965119645.1 | Owenia fusiformis | OZ221967.1 | 18,801 | same sample: in assembly | mitogenome-only assembly, labelled "Chromosome" by NCBI |
| GCA_965276055.1 | Harmothoe areolata | CBDHZN010000007.1 | 77,074 | same sample: in assembly | > 30 kb: possibly concatenated copies, verify |
| GCA_059996285.1 | Harmothoe imbricata | MK858187.1 | 15,694 | **SUBSTITUTE: same species name, different sample** | 2 same-name records from 2 samples; identity not verified |

A same-name record is used only when no same-sample record exists; it is flagged and listed in QC, because
NCBI identifications are not checked. The INSDC original is preferred over its RefSeq `NC_` copy. Annelida:
107 assemblies with the mitogenome inside, 65 same BioSample, 44 substitutes, 35 none.

### 6. Species being sequenced (GoaT)

The **GoaT_pipeline** sheet lists species that [GoaT](https://goat.genomehubs.org) reports as in progress but
that have no NCBI assembly yet — 368 Annelida species. Nereididae, for example:

| Species | goat_sequencing_status | goat_projects |
|---|---|---|
| Hediste diversicolor | in_assembly | ATLASEA; DTOL |
| Nereis pelagica | in_assembly | ATLASEA; DTOL |
| Alitta succinea | data_generation | ATLASEA; CANBP; DTOL |
| Perinereis cultrifera | data_generation | ATLASEA; DTOL |
| Hediste sinesimplex | in_progress | ATLASEA |
| Neanthes rubicunda | sample_acquired | ATLASEA |

GoaT status, earliest to latest: `sample_collected` → `sample_acquired` → `data_generation` → `in_assembly`
→ `insdc_open` (assembly public) → `published`; `in_progress` means reported as ongoing without a stage.
Species that already have an assembly show their GoaT status in the **Species** sheet
(`goat_sequencing_status`).

The same question can be asked to GoaT directly in a browser:

```text
https://goat.genomehubs.org/search?query=tax_tree(Annelida)%20AND%20tax_rank(species)%20AND%20sequencing_status&result=taxon&fields=sequencing_status,long_list
```

Replace `Annelida` with any taxon; write `sequencing_status=in_assembly` to see one stage only.

### 7. Cross-checks and QC

Assembly lists from NCBI Datasets, Entrez `assembly` and GoaT are compared (Annelida: 252 in Datasets, 252 in
Entrez, GoaT's 250 all included). Examples from the **QC** sheet:

| Scope | ID | Name | Message |
|---|---|---|---|
| mitogenome | GCA_059746215.1 | Tubifex tubifex | no mitogenome from the assembly's own sample; same-name substitute MW690579.1 |
| assembly | GCA_043381215.1 | Platynereis dumerilii | sequencing_tech 'PacBio' declares PacBio but no linked PacBio run |
| assembly | GCA_965119645.1 | Owenia fusiformis | mitogenome-only (< 1 Mb): not a nuclear genome |
| worms | 1872991 | Maea johnstoni | WoRMS status 'superseded combination' → accepted name Magelona johnstoni |

### 8. Change report

After `--update`, the **Changes** sheet has rows such as `new assembly`, `no longer listed`, or
`field changed | Assembly Level | Scaffold → Chromosome`; when nothing changed it says so.

### 9. Mitogenome x transcriptome pairs

`<taxon>_mito_rna_pairs.tsv` (sheet **Mito_RNA_pairs**) pairs each mitogenome that comes from an assembly's own
sample with the RNA-seq / Iso-Seq / ONT RNA runs of the same genome project. `pair_level`: 1 same specimen,
2 same project but a different specimen, 3 same project, specimen unknown. SUBSTITUTE mitogenomes are never paired.
One run per mitogenome is marked `recommended_run=Y`: best level, then PolyA, then paired-end, then most bases.

## Mitogenome modes

```bash
# one complete mitogenome per species (RefSeq NC_ first, then circular, then longest), with NCBI lineage
python3 genome_inventory.py mito Annelida -o Annelida_mito
# + public transcriptomic runs of each species: pair A = same individual, B = same species only
python3 genome_inventory.py mito Annelida -o Annelida_mito --join-sra
# close-relative reference mitogenomes for rna2mt seeding: species > genus > family > order > class
python3 genome_inventory.py refs "Perinereis aibuhitensis" -o refs_out -n 3
python3 genome_inventory.py refs "Perinereis aibuhitensis" -o refs_out --exclude-species "Perinereis aibuhitensis"
```

- **mito**: nuccore query `txid<id>[Organism:exp] AND mitochondrion[filter] AND biomol_genomic[PROP] AND
  10000:60000[SLEN] AND ("complete genome"[Title] OR srcdb_refseq[PROP])`; a query over 9 999 hits is split by length.
  UNVERIFIED records are dropped. Outputs `<taxon>_mitogenome_list.tsv`, `<taxon>_mito_sra.tsv` (with `--join-sra`)
  and an xlsx. Options: `--min-len`, `--max-len`, `--any-title`, `--sra-batch`.
- **refs**: nearest rank first; per species one record, RefSeq and longer first, genera interleaved
  (`--no-diverse-genera` to turn off). A record is used only when its GenBank file annotates all 13 standard
  protein-coding genes (`--min-pcg`) and is not UNVERIFIED; otherwise the next record of that species is tried.
  `--exclude-species` names are resolved through NCBI Taxonomy (synonyms and lower ranks included).
  Outputs `refs.fasta`, `refs/<accession>.fasta`, `refs.gb`, `refs.tsv` (`rank_found`, why chosen) and
  `refs_candidates.tsv` (every record checked, with the reason it was rejected); prints the NCBI mitochondrial
  genetic code of the target. GenBank files are cached in `<out>/raw/gb/`. Options: `-n`, `--exclude-acc`, `--min-len` (12000),
  `--max-len`, `--complete-only`, `--max-rank` (class), `--taxid`.

## Download genomes (genome_download.py)

genome_download.py selects assemblies with explicit filters, downloads the files from NCBI Datasets, verifies every
file against NCBI's md5, and keeps a manifest so a rerun fetches only what is new or updated. It replaces
script_lib/07_下载/ncbi_datasets_v9.3.py; the old options (-i, --mode, --include, --max_tasks, -kfs, --auto_retry, ...)
still work. Standard library only. Design and exact filter semantics: [docs/DOWNLOAD_DESIGN.md](docs/DOWNLOAD_DESIGN.md);
errors met so far: [docs/TROUBLESHOOTING.md](docs/TROUBLESHOOTING.md).

```bash
# shortest form: positional taxon, output folder Siboglinidae_genomes, ready-made filter set, preview only
python3 genome_download.py Siboglinidae --preset chromosome -n
# preview: best chromosome-level assembly of each Siboglinidae species, why every other one was left out
python3 genome_download.py -t Siboglinidae -o sib --best-per-species --assembly-level chromosome,complete --dry-run
# download genome + GFF3 + protein, gzipped, one folder per format, files named Genus_species_ACC
python3 genome_download.py -t Siboglinidae -o sib --best-per-species --include genome,gff3,protein --gzip \
    --layout by-format --rename species
# from the inventory: HiFi + Hi-C assemblies, with their same-sample mitogenome
python3 genome_download.py --inventory Annelida_assemblies.tsv --require-data HiFi,Hi-C --mito fasta,gb -o hifi
# an accession list (old v9.3 usage still works)
python3 genome_download.py -i accessions.txt -o out --mode all --include genome,gbff,gff3
```

- **Inputs:** TAXON (positional, or -t) name or taxid (with descendants), -i accession file / --accessions, --inventory TSV of this repo.
- **Filters:** --source refseq|genbank|all|prefer-refseq|prefer-genbank (GCA/GCF twins deduplicated),
  --versions latest|all, --assembly-level, --refseq-category, --exclude-atypical / -mag / -contaminated / -alternate /
  -mito-only / -ani-failed, --released-after/-before, --min-size/--max-size, --max-contigs, --min-contig-n50,
  --min-scaffold-n50, --min-busco, --min-checkm-completeness, --max-checkm-contamination, --if-missing drop|keep,
  --annotated yes|no, --species / --exclude-species (comma or @file, --fuzzy-names), --taxids / --exclude-taxids,
  --exclude-accessions, --best-per-species, --max-per-species, --max-per-genus; with --inventory: --require-data,
  --same-sample-mito, --where "COL>=N".
- **Files:** --include genome,gff3,gtf,gbff,rna,cds,protein,seq-report,summary; --gzip; --layout flat|by-assembly|by-format;
  --rename accession|species|legacy; --dehydrated (dehydrated package + rehydration); --mito fasta,gb.
- **Every run writes** filter_reasons.tsv (every assembly: selected or the reasons it was filtered, rank in its species),
  selection.tsv, assemblies_selected.tsv (same columns as the inventory table), update_report.tsv (new / updated /
  incomplete / unchanged / superseded / replaced / suppressed_or_withdrawn / no_longer_selected), manifest.json/.tsv
  (accession, version, time, files, md5) and run_summary.json.
- **Updates:** rerun the same command. Old versions are recorded as superseded and their files kept
  (--on-superseded move puts them in _superseded/); nothing is deleted.
- **Reliability:** per-assembly retries with backoff, --threads, resumable (verified zips are reused, rehydration skips
  files whose md5 matches), NCBI_API_KEY / --api-key, exit codes 0 ok / 1 some failed or not found / 2 usage /
  3 NCBI metadata error / 4 direct check failed. Snakemake: [examples/Snakefile](examples/Snakefile).
- **Direct connection:** downloads never use proxy variables (no fallback). `--ncbi-proxy direct` (default); `auto` lets
  only the metadata queries retry through the proxy (WARNING, recorded in run_summary.json), file downloads stay direct;
  `env` (= `--allow-proxy`) proxies both, explicitly.
  To prove it, wrap the run in `direct-download run --log-dir LOG -- python3 genome_download.py ...`.

### Defaults, presets and short flags

`genome_download.py -h` lists the 15 everyday options, `--help-all` every option. Every older command line keeps working
(hidden v9.3 spellings: `--output_dir`, `--max_tasks`, `--input2_extract`, `--allow-proxy`, `-kfs`, ...).

- **TAXON** is positional (`-t` is the same thing). Giving both with different values, or TAXON with `-i` / `--accessions`,
  or a TAXON that is an existing file, exits with code 2.
- **-o** is optional: `<taxon>_genomes` (taxon with spaces or a taxid is made filename-safe: `Homo_sapiens_genomes`,
  `6340_genomes`), `<inputfile stem>_genomes` for `-i`.
- **Inventory:** if `./<taxon>_genome_inventory/<taxon>_assemblies.tsv` exists, it is used automatically (path and date
  are printed and stored in run_summary.json) and the run is limited to its rows; `--no-inventory` switches this off.

| `--preset` | expands to |
|---|---|
| `reference` | `--refseq-category reference --source prefer-refseq --versions latest --exclude-atypical` |
| `best` | `--best-per-species --source prefer-refseq --versions latest --exclude-atypical --exclude-mag --exclude-contaminated --exclude-alternate --exclude-mito-only` |
| `chromosome` | `best` + `-l complete,chromosome` |
| `annotated` | `best` + `--annotated yes -F genome,gff3,protein,cds,rna,summary` |
| `phylo` | `best` + `-F genome,protein,summary --gzip --rename species` (BUSCO / patchwork input) |
| `mirror` | `--source all --versions latest -F genome,gff3,gbff,protein,summary --on-superseded move` |

A preset only sets defaults: any flag you type replaces that one value (`--preset chromosome -l complete` keeps only
complete). Switches such as `--exclude-mag` cannot be switched off one by one; write the expanded flags instead.
`--preset list` prints the table; the run log and run_summary.json record the preset.

| short | long | | short | long |
|---|---|---|---|---|
| `-t` | `--taxon` | | `-F`, `-f` | `--include` (also `--formats`) |
| `-i` | `--inputfile` | | `-g` | `--genus` (exact genus, comma or @file) |
| `-o` | `--out` | | `-T` | `--taxids` |
| `-s` | `--source` | | `-j` | `--threads` |
| `-l` | `--assembly-level` | | `-r` | `--retries` |
| `-n` | `--dry-run` | | | |

### Comparison

From each tool's documentation (ncbi-genome-download README, genome_updater README, datasets 18.x --help); only
genome_download.py was run here. "?" = not verified, check before citing.

| | genome_download.py | ncbi-genome-download | genome_updater | datasets CLI |
|---|---|---|---|---|
| metadata source | Datasets v2 API | FTP assembly_summary | FTP assembly_summary | Datasets v2 API |
| taxon with descendants | yes | no, exact taxids (?) | yes | yes |
| RefSeq + GenBank, twin dedup | yes (prefer-refseq/genbank) | one section per run (?) | both, no dedup (?) | --assembly-source all, no dedup |
| level, RefSeq category, latest version | yes | level, category; latest only (?) | yes | yes |
| atypical / MAG exclusion | yes, + contaminated, ANI failed | no (?) | via custom filter (?) | yes |
| release-date range | yes | no (?) | yes | yes |
| size, contigs, N50 thresholds | yes | no | via custom filter (?) | no |
| BUSCO / CheckM thresholds | yes, missing values explicit | no | no (?) | no |
| annotated yes/no | yes | no | no (?) | --annotated (yes only) |
| species/taxid include + exclude lists | yes | include (genera, taxids) | include (?) | include |
| best N per species / genus | yes, documented rank key | no | top N per taxon (?) | no |
| HiFi / Hi-C / same-sample mitogenome | yes (inventory) | no | no | no |
| reasons table for every record | yes | no | no | no |
| formats | genome gff3 gtf gbff rna cds protein seq-report summary (+ mitogenome) | many FTP files incl. rm, wgs, assembly stats | any FTP file suffix | genome gff3 gtf gbff rna cds protein seq-report |
| md5 check | every file, before it is placed | yes (md5checksums.txt) | yes, optional (?) | md5sum.txt provided (?) |
| incremental update + report | yes, manifest + update_report | skips existing files (?) | yes, added/removed report | no |
| dehydrated bulk download | yes | no | no | yes |
| GTDB taxonomy | no | no | yes | no |
| dependencies | Python ≥ 3.8 stdlib | Python + pip packages | bash, wget/curl, awk | Go binary |

## Output files

`<out>/<Taxon>_genome_inventory_<YYYYMMDD>.xlsx` plus the same tables as `.tsv`:

| Sheet | One row per | Main columns |
|---|---|---|
| Assemblies | assembly (GCA; paired GCF in `Assembly Paired Assembly Accession`) | 41 NCBI columns, taxonomy, data types and run accessions, same-specimen types, mitogenome |
| Species | species (taxid) | representative assembly, all assemblies, data types, mitogenome, GoaT status |
| Runs | SRA run of these species | RunInfo, library protocol, category + rule + confidence, linked assemblies, specimen |
| Mitogenomes | nuccore mitochondrial record | length, topology, BioSample, relation to assemblies |
| QC | issue | scope, ID, name, message |
| Changes | difference from the previous run | change, assembly, field, old, new |
| GoaT_pipeline | species being sequenced without an NCBI assembly | class, order, family, status, projects |
| Query | — | parameters, rules, counts |

Columns ending in `_derived` are computed by this tool, each with a documented rule; all other values are
copied from NCBI unchanged. The `.xlsx` stores text as text; in the `.tsv` files, text starting with
`= + - @` gets a leading `'` so spreadsheets cannot run it as a formula.

## How it works

| Step | Source |
|---|---|
| Assembly list and metadata | NCBI Datasets v2 (NCBI moved the retired Assembly/Genome websites to Datasets in June 2024); cross-checked with Entrez `assembly` and GoaT |
| Sequences inside each assembly | NCBI FTP `*_assembly_report.txt` (all sequence names in one request); Datasets `sequence_reports` as fallback |
| Raw data | SRA RunInfo + SRA XML (title, design, library protocol) |
| Same specimen | ENA `related_sample_accession` (`derived_from`, `same_as`, `has_part`) and the `tolid` sample attribute |
| Mitogenome records | nuccore by species (10–100 kb) and by BioSample (any length) |
| Taxonomy | NCBI Taxonomy; WoRMS `AphiaRecordsByMatchNames` |
| Species being sequenced | GoaT API (`sequencing_status`, `long_list`) |

**Linking runs to an assembly** (only runs of the same species or a subspecies): `biosample` (same BioSample)
> `bioproject` (same project, or parent/child) > `sibling_project` (both projects share a direct parent —
how Sanger/DToL/ERGA submit: *Acholoe squamosa* reads are in PRJEB59385 under the umbrella PRJEB59386, the
assembly in PRJEB60118). Runs of the species without such a link are counted only in the Species sheet.

**Data types** (first match wins; keywords from experiment title, design, library name and protocol):

| Category | Rule |
|---|---|
| Hi-C | LibraryStrategy = Hi-C, or Hi-C / Omni-C / Arima / Dovetail / proximity-ligation keyword (not RNA) |
| HiFi | PacBio + HiFi/CCS keyword; Revio/Vega; Sequel IIe without keyword (low confidence) |
| CLR | PacBio + CLR/subread keyword; RS / RS II / Sequel (medium confidence) |
| PacBio_unknown | Sequel II without keyword (listed in QC) |
| ONT / ONT_RNA | Oxford Nanopore genomic / transcriptomic |
| Iso-Seq / RNA-seq | PacBio transcriptomic / short-read transcriptomic |
| short_read_WGS | WGS on Illumina, BGI, DNBSEQ … |
| 10x_linked | 10x / Chromium / linked-read / stLFR / TELL-seq keyword |
| Other | metagenomic, amplicon, RAD-seq … |

**Mitogenome priority**: in the assembly (sequence labelled mitochondrion, or named mito/MT/chrM) > record
with the assembly's BioSample > record with the BioSample of linked raw data > same species name
(SUBSTITUTE). Within a level: INSDC original > complete > circular > ≥ 10 kb > newest.

## Limitations

- **Unpublished raw data cannot be linked.** 33 of 195 Annelida primary assemblies have no public reads
  (e.g. *Platynereis dumerilii*, early Sanger-read genomes, 2026 releases not yet in SRA or ENA); QC lists them.
- **Unlabelled mitogenomes are not detected.** A mitochondrial contig with a generic name inside an assembly
  needs sequence screening (e.g. BLAST), which this tool does not do.
- **Substitute mitogenomes are not identity-checked**; verify them (e.g. COI against the assembly) before use.
- **GoaT status is self-reported** by sequencing projects and may lag; "in progress" does not guarantee a release.
- **Same-specimen evidence exists only where submitters recorded ToLIDs or sample relations** (mostly
  Sanger / DToL / ERGA); elsewhere it is `unknown`, which does not mean a different specimen.
- Data-type rules depend on submitter text; uncertain calls carry `low` confidence or `PacBio_unknown`.

## Testing

```bash
python3 -m pytest -q tests        # offline, uses trimmed real NCBI responses (inventory and download)
```

## Acknowledgements

Data from NCBI (Datasets, E-utilities, FTP), ENA, GoaT / genomehubs and WoRMS. `ncbi.py` and `xlsx.py` are
adapted from [yzz_taxonomy_workflow](https://github.com/deyuanyang92-dev/yzz_taxonomy_workflow)
(`modules/sra`), whose `sra` module inventories all SRA runs of a taxon. First developed in
[Temp_scripts](https://github.com/deyuanyang92-dev/Temp_scripts); this repository is the maintained home.

Related tools: [GoaT](https://goat.genomehubs.org), NCBI `datasets`, ncbi-genome-download, genome_updater,
kingfisher, pysradb, ffq. None of them links assemblies to their raw data, specimens and same-sample
mitogenomes for a whole taxon.

## License

No license has been chosen yet.
