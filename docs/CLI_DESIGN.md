# CLI design: unified options for genome_download.py and genome_inventory.py

Status: design (2026-11-30, branch feature/cli-unify). Goal: simple to use, same habits as the user's own tools
(organise-sra, g2t, Mitom, wgs_skim) and the tools in SOFTWARE_SURVEY.md. **Every current command line keeps working.**
Sources: ORG = organise-sra (`download`/`locate`, checked with `-h`), NGD = ncbi-genome-download (not installed here,
flags from memory: verify before release), GU = genome_updater (README, checked), DS = NCBI datasets 18.x (`--help`, checked).

## 1. Options of genome_download.py (final name | aliases | matches | default)

| final name | aliases (all still accepted) | matches | default |
|---|---|---|---|
| `TAXON` (positional, optional) | `-t`, `--taxon` | ORG positional taxon; DS `genome taxon` | none |
| `-i`, `--inputfile` | | DS `--inputfile`; v9.3 | none |
| `--accessions` | | NGD `-A` (not given a short flag, see 2) | none |
| `--inventory` | | own | auto: `<taxon>_genome_inventory/<taxon>_assemblies.tsv` if present |
| `--no-inventory` (new) | | own | off; stops the auto-use above |
| `-o`, `--out` | `--output_dir` (hidden) | ORG/GU/NGD `-o` | `<taxon>_genomes`; `<inputfile stem>_genomes` for `-i` |
| `--preset` (new) | | own (GU `-A` style ranking) | none |
| `-s`, `--source` | | NGD `-s` (section), GU `-d`, DS `--assembly-source` | prefer-refseq (taxon/inventory), all (lists) |
| `--versions` | | GU `-v`, DS `--assembly-version` | latest (taxon/inventory), all (lists) |
| `-l`, `--assembly-level` | | NGD `-l`, GU `-l`, DS `--assembly-level` | all levels |
| `--refseq-category` | | NGD `-R`, GU `-c`, DS `--reference` | any |
| `--exclude-atypical`, `--exclude-mag`, `--exclude-contaminated`, `--exclude-alternate`, `--exclude-mito-only`, `--exclude-ani-failed` | | DS `--exclude-atypical`, `--mag exclude` | off |
| `--released-after`, `--released-before` | | DS same; GU `-D`/`-E` | none |
| `--min-size` `--max-size` `--max-contigs` `--min-contig-n50` `--min-scaffold-n50` `--min-busco` `--min-checkm-completeness` `--max-checkm-contamination` | | own | none |
| `--if-missing` | | own | drop |
| `--annotated` | | DS `--annotated` | any |
| `--species`, `--exclude-species`, `--fuzzy-names` | | NGD `-S`/`-g` (name match) | none |
| `-g`, `--genus` (new) | | NGD `-g/--genera` | none; comma or @file, exact genus |
| `-T`, `--taxids` | | NGD `-T`/`-t`, GU `-T` | none |
| `--exclude-taxids`, `--exclude-accessions` | | GU `-T ^id` | none |
| `--best-per-species`, `--max-per-species`, `--max-per-genus` | | GU `-A species:N`, `-A genus:N` | off |
| `--require-data`, `--same-sample-mito`, `--where` | | own (inventory) | none |
| `--server-prefilter` | | own | off |
| `-F`, `--include` | `-f`, `--formats` | NGD `-F`, GU `-f`, ORG `-f`, DS `--include` | genome,gff3,gbff,summary |
| `--gzip`, `--layout`, `--rename` | `-kfs`/`--keep_files_in_subdir` (hidden) | NGD `--flat-output` | off, flat, accession |
| `--mito`, `--mito-allow-substitute` | | Mitom `fetch` output | none |
| `--engine`, `--datasets`, `--dehydrated` | `--ncbi_datasets_env` (hidden) | DS | http |
| `-j`, `--threads` | `--max_tasks` (hidden) | ORG `-j/--jobs`, GU `-t`, NGD `-p`, g2t `--max_tasks` | 3 (unchanged) |
| `-r`, `--retries` | | NGD `-r`, ORG `--retries` | unchanged |
| `--retry-wait`, `--work-dir`, `--keep-work`, `--on-superseded`, `--verify-existing` | `--input2_extract` (hidden) | own; GU `-m` | unchanged |
| `-n`, `--dry-run` | | NGD `-n`, ORG `--dry-run`, GU `-k`, DS `--preview` | off |
| `--ncbi-proxy {auto,direct,env}` (new) | `--allow-proxy` = `env` | ORG `--ncbi-proxy` | auto (see 5) |
| `--direct-check`, `--api-key`, `--email`, `--version` | | ORG, DS | unchanged |
| `--help-all` (new) | | | |
| hidden v9.3 options | `--auto_retry` `--max_auto_retries` `--remove_zip` `--suffix2_unzip_results` `--if_remove_temples` `--which_files_are_temples` `--deduplicate_input` `--mode` | v9.3 | unchanged behaviour, `help=SUPPRESS` in `-h`, listed in `--help-all` |

genome_inventory.py: keep positional `taxon`, `-o` (default `<taxon>_genome_inventory`); add `-t/--taxon` as an
alias of the positional, `--ncbi-proxy` (same meaning), `-h`/`--help-all` split is not needed (11 options).

## 2. Short flags added (all free in both scripts; `allow_abbrev=False` stays)

| flag | meaning | why / conflict check |
|---|---|---|
| `-s` | `--source` | NGD `-s refseq|genbank`: same values accepted |
| `-l` | `--assembly-level` | NGD and GU `-l`; also accept GU spellings (`"complete genome"` -> complete) |
| `-F`, `-f` | `--include` | NGD `-F`; GU and ORG `-f`. Map NGD names: fasta->genome, genbank->gbff, gff->gff3, protein-fasta->protein, cds-fasta->cds, rna-fasta->rna, assembly-report->seq-report; GU suffixes (`genomic.fna.gz` ...) -> same, unknown -> exit 2 |
| `-g` | `--genus` | NGD `-g`; GU `-g` (organism group) is not supported |
| `-T` | `--taxids` | NGD/GU `-T` |
| `-j` | `--threads` | ORG `-j` |
| `-r` | `--retries` | NGD `-r` |
| `-n` | `--dry-run` | NGD `-n` |

Deliberately NOT added: `-A` (NGD = accessions, GU = top-N: opposite meanings), `-R` (NGD = refseq category,
GU = retries), `-p`/`-P` (NGD parallel / progress bar, ORG `-p` = BioProjects), `-t` as threads (GU and ORG
use `-t` for threads; here `-t` stays taxon, as decided), `-c`, `-k`, `-m`, `-d`.

## 3. Presets (`--preset NAME`; one name; explicit flags always win)

| name | expands to |
|---|---|
| `reference` | `--refseq-category reference --source prefer-refseq --versions latest --exclude-atypical` |
| `best` | `--best-per-species --source prefer-refseq --versions latest --exclude-atypical --exclude-mag --exclude-contaminated --exclude-alternate --exclude-mito-only` |
| `chromosome` | `best` + `-l complete,chromosome` |
| `annotated` | `best` + `--annotated yes -F genome,gff3,protein,cds,rna,summary` |
| `phylo` | `best` + `-F genome,protein,summary --gzip --rename species` (BUSCO / patchwork input) |
| `mirror` | `--source all --versions latest -F genome,gff3,gbff,protein,summary --on-superseded move` (GU-style mirror) |

Rules: preset values are applied as argparse defaults before parsing, so any flag on the command line replaces that
one value (`--preset chromosome -l complete` keeps only complete). Store-true filters set by a preset cannot be
switched off one by one (Python 3.8 has no BooleanOptionalAction); use the expanded flags instead. `--dry-run` and
run_summary.json print the preset and the full expanded command line. `--preset list` prints this table.

## 4. Default `-h` (15 options; `--help-all` shows everything grouped as today)

`TAXON`/`-t`, `-i`, `--inventory`, `-o`, `--preset`, `-s`, `-l`, `-F`, `--species`, `--best-per-species`,
`--mito`, `-j`, `-n`, `--ncbi-proxy`, `--help-all` (plus `-h`, `--version`), followed by 4 examples:
`genome_download.py Siboglinidae --preset chromosome -n` / `genome_download.py -i acc.txt -F genome,gff3` /
`genome_download.py Annelida --require-data HiFi --mito fasta` (inventory picked up automatically) / old v9.3 line.

## 5. Conflicts and risks

1. Positional TAXON and `-t` both given with different values -> exit 2. TAXON plus `-i`/`--accessions` -> exit 2
   (TAXON is not used as a project name, unlike ORG). A TAXON that is an existing file -> exit 2 with "use -i".
2. Default `-o`: taxon with spaces or a taxid -> sanitise (`Homo sapiens` -> `Homo_sapiens_genomes`, `6340_genomes`).
   Old scripts always pass `-o`, so nothing changes for them.
3. Auto-inventory: used only when the file exists under the cwd and its taxon matches; a stale inventory silently
   narrows to its rows -> print the path and its date, record in run_summary.json; `--no-inventory` turns it off.
   It also changes `--source`/`--versions` defaults only as `--inventory` already does.
4. `--ncbi-proxy`: `direct` = today's default (no proxy anywhere); `auto` = metadata queries try direct, on
   failure retry via http(s)_proxy with a WARNING line and a run_summary entry; **file downloads always direct**
   (fail, never proxy); `env` = `--allow-proxy` (proxy for both, explicit). Choosing `auto` as default is a
   behaviour change for metadata only; keep `direct` if the user prefers zero change. `--direct-check` unchanged.
5. `-F` NGD/GU format names differ from DS names; mapping table above must be tested; unknown name = exit 2.
6. `-g` exact genus differs from NGD substring matching; `--fuzzy-names` gives substring.
7. Same letter, different meaning across tools: `-t` (taxon here, threads in GU/ORG), `-T` vs `-t` case, `-f`.
   Mention in README "coming from ngd / genome_updater" table.
8. NGD flags are [memory]; verify against `ncbi-genome-download -h` before writing the README table.
9. Hidden legacy options must still parse: a test runs every v9.3 example line and the current README examples
   with `--dry-run` and compares selection.tsv with the old version.
10. webapp.py builds command lines: keep it on long option names.

## 6. Implementation notes (2026-11-30, branch feature/cli-unify)

Implemented as specified. Choices where this document was ambiguous (simplest taken):
- `--ncbi-proxy` default is `direct` (user's rule: never fall back to a proxy silently), also for genome_inventory.py.
  This is a behaviour change for genome_inventory.py, which used to honour http(s)_proxy implicitly; use `--ncbi-proxy env`.
  `auto` falls back only on connection errors (not HTTP status errors) and never for file downloads.
- Auto-inventory applies to both the positional TAXON and `-t`, and replaces the taxon input by the inventory (as
  `--inventory` does). Inventory folder / file names use the taxon with unsafe characters replaced by `_`.
- Default `-o` for `--inventory` alone is `<inventory stem>_genomes`; for `--accessions` alone `accessions_genomes`.
- `--genus` is a new filter in dlcore.Filters (`genus`), exact (case-insensitive), substring with `--fuzzy-names`.
- `-l all` = no level filter; `complete_genome` accepted; `-F` accepts the ngd / genome_updater names of section 2.
- Short `-h` hides everything outside the 15 options by setting help to SUPPRESS; hidden aliases are separate options.
- Presets are stored as the option lists of section 3 and turned into argparse defaults by parsing them.
- genome_inventory.py: `--ncbi-proxy` added, `-t/--taxon` added; TAXON optional only so that `-t` can replace it.

UNVERIFIED: the ncbi-genome-download (NGD) flags and format names (section 1/2 sources, `-F` name mapping) come from
memory; ncbi-genome-download is not installed here. The READMEs therefore do not mention ngd flags (the `-F` ngd/GU name
mapping is implemented and tested against this document only). Verify with `ncbi-genome-download -h` before documenting.
