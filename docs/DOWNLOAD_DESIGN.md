# genome_download.py — design notes

Status: 2026-11-30, version 1.0 (branch feature/genome-download). Code: genome_download.py (I/O, CLI) and dlcore.py
(pure selection / planning logic, unit-tested offline in tests/test_download.py).

## 1. Why a new script in this repository

The starting point was script_lib/07_下载/ncbi_datasets_v9.3.py: it wraps the datasets CLI for an accession list
(download → unzip → md5 → collect, with --mode stages and auto-retry), but it cannot select assemblies by taxon, has no
filters and keeps no record of what was downloaded. This repository already has the pieces a selector needs:
ncbi.Client (Datasets v2 REST + Entrez with rate limiting, NCBI_API_KEY), core.assembly_row (the 41 NCBI columns),
core.LEVEL_ORDER / core.num and core.representative (the "best assembly of a species" rule used by the inventory).
genome_download.py reuses them, so the inventory table and the download selection describe assemblies the same way.

## 2. Pipeline

1. **Metadata.** --taxon: GET genome/taxon/{taxid}/dataset_report (all pages). Accession list / inventory: GET
   genome/accession/{a,b,...}/dataset_report in batches of 100 with filters.assembly_version=all_assemblies (without it
   an older version such as GCF_000326865.1 is not returned). Taxonomy (lineage, genus, species) comes from Entrez
   taxonomy via core.parse_taxonomy_xml and is cached in <out>/_meta/taxonomy.json.
2. **Records.** dlcore.make_record turns each report into a flat record (status current/previous, atypical warnings,
   MAG flag from genome_notes / assembly_type, BUSCO, CheckM, ANI status, annotation present, inventory row if any).
   BUSCO is only computed by NCBI for RefSeq annotation; borrow_pair_busco copies it to the GenBank twin and the
   record notes "busco_from_pair:GCF_...".
3. **Selection** (dlcore.select) in four stages; every record gets one row in filter_reasons.tsv
   (decision, stage, all reasons, notes, rank inside its species, rank key in words).
   - record: every per-record filter, *all* failing reasons listed (not just the first)
   - exclude: --exclude-accessions
   - pair: --source prefer-refseq / prefer-genbank. Pair links are built in both directions over all records
     (dlcore.pair_links): NCBI does not always mirror paired_accession (GCF_000326865.1 -> GCA_000326865.1, but
     GCA_000326865.1 -> GCF_000326865.2), so exclusion and preference check every twin, not one field.
   - --inventory: rows often list only the GCA. The twins named in the inventory column "Assembly Paired Assembly
     Accession" and in the reports' paired_accession are fetched in a second call so prefer-refseq can choose; a twin
     NCBI does not return is logged, not counted as not_found. The twin gets the inventory row of its partner.
   - cap: --max-per-species / --best-per-species, then --max-per-genus
4. **Plan** (dlcore.plan_update) against manifest.json (schema 2: entries keyed by the full accession, so
   --versions all keeps v1 and v2 side by side; "current" maps each base accession to its highest complete version;
   a schema 1 manifest is migrated on load, history first, live entries win, migrated_from_schema recorded):
   new / updated (a newer version of an assembly whose older version is held) /
   incomplete (a requested format missing, or a recorded file missing or failing md5 with --verify-existing) /
   unchanged. classify_gone reports manifest entries not selected any more: superseded, replaced (NCBI status
   previous), suppressed_or_withdrawn (Datasets no longer returns the accession), no_longer_selected.
5. **Download** (unless --dry-run): per assembly, Datasets REST download zip (default engine http = urllib with no proxy
   handler) or the datasets CLI (--engine datasets). --dehydrated: one dehydrated package per 100 assemblies, then
   rehydration (datasets rehydrate, or our own reader of ncbi_dataset/fetch.txt that skips files whose md5 already
   matches). Every package records its request (accessions + Datasets include list) in <zip or dir>.request.json;
   a cached zip / dehydrated directory is reused only when its record covers what this run needs. Dehydrated work
   directories are named dehydrated_NNNN_<sha1 of request>, so a changed batch never reuses an old directory. A
   cached zip without a record (made before this change) is reused only if it contains every wanted format. collect
   fails ("not in package", "package was fetched without X") instead of recording a never-requested format as absent.
6. **Collect** (genome_download.collect): every wanted member is streamed to a .part file while its md5 is computed and
   compared with md5sum.txt from the package; optional gzip; only when all members verify are the .part files renamed
   into place, so a failed assembly leaves no partial files. The batch assembly_data_report.jsonl is cut down to the
   assembly's own line (format "summary"); its manifest md5 is that of the written file (ncbi_md5 keeps NCBI's md5 of
   the whole batch file). The same holds for every --gzip file.
7. **Record** in manifest.json / manifest.tsv (accession, version, status, time, files with md5 and size,
   formats_absent = formats NCBI does not have for this assembly, e.g. rna for most viruses). A replaced version moves
   to status superseded with superseded_by, only after the downloads and only forward: an entry is superseded when a
   higher version of the same assembly is selected and complete and the entry itself is not selected. Its files stay
   where they are (default) or move to <out>/_superseded/ with --on-superseded move (logged in file_actions.log).
   Nothing is ever deleted from <out>.
8. **Mitogenomes** (--mito, needs --inventory) are planned on their own, after the genome downloads and whether or
   not anything else was downloaded: for every selected entry with status complete, a kind already held for the same
   mito_accession (file_ok, md5 with --verify-existing) is skipped, the rest are fetched. Results in mito_report.tsv;
   failures as "acc:kind" in run_summary.json mito_failed and exit code 1. --dry-run only logs the mito plan.

## 3. Filter semantics

All filters are AND-combined and applied client-side so that filter_reasons.tsv is complete (--server-prefilter moves
--source refseq/genbank, --exclude-atypical and --exclude-mag to the server for huge taxa; those records are then
absent from the reasons table).

| option | field (Datasets report) | rule |
|---|---|---|
| --source refseq / genbank / all | accession prefix | GCF / GCA / both |
| --source prefer-refseq / prefer-genbank | paired_accession | when both members of a pair survive stage 1, drop the non-preferred one. Pairing uses the paired_accession field, not the number, because versions differ (GCF_000326865.2 ↔ GCA_000326865.1). If the preferred twin failed a filter, the other stays with note twin_<acc>_not_eligible. |
| --versions latest | assembly_status | drop status "previous" (reason gives current=...). Default latest for taxon/inventory; for accession lists the default is "all" = exactly the versions listed. Suppressed assemblies are not returned by Datasets at all. |
| --assembly-level | assembly_level | complete, chromosome, scaffold, contig (any of) |
| --refseq-category | refseq_category | reference = "reference genome"; na = anything else |
| --exclude-atypical | atypical.is_atypical | any atypical warning |
| --exclude-mag | genome_notes / assembly_type | "derived from metagenome" |
| --exclude-contaminated | atypical.warnings | a warning containing "contaminated" |
| --exclude-alternate | assembly_type | "alternate-pseudohaplotype" |
| --exclude-mito-only | total_sequence_length | < 1 Mb (in practice mitogenomes submitted as assemblies; NCBI flags them atypical "genome length too small") |
| --exclude-ani-failed | average_nucleotide_identity.taxonomy_check_status | Failed |
| --released-after / --released-before | release_date | inclusive, YYYY-MM-DD string comparison |
| --min-size / --max-size | total_sequence_length | inclusive, bp, k/M/G suffix |
| --max-contigs | number_of_contigs | inclusive |
| --min-contig-n50 / --min-scaffold-n50 | contig_n50 / scaffold_n50 | inclusive, bp |
| --min-busco | annotation_info.busco.complete | fraction; 90 is read as 90 % |
| --min-checkm-completeness / --max-checkm-contamination | checkm_info | NCBI reports percent; the option accepts 95 or 0.95 |
| --annotated yes / no | annotation_info present | any annotation, including submitter annotation on GCA (GCA_000326865.1 has JGI annotation) |
| --species / --exclude-species | organism name and species from taxonomy | case-insensitive, whole leading words: "Hirudo" selects every Hirudo species, "Hirudo medicinalis" also its subspecies/strains; --fuzzy-names = substring. Comma list or @file. |
| --taxids / --exclude-taxids | taxid and all ancestors | a genus taxid selects the genus |
| --exclude-accessions | accession and paired accession | a versioned accession excludes that version; unversioned excludes every version; the twin of a listed accession is excluded too |
| --require-data | inventory data_types_derived | every listed type present (HiFi, Hi-C, ONT, ...) |
| --same-sample-mito | inventory mito_source_derived | starts with "same sample" |
| --where COL op V | any inventory column | = != ~(regex, case-insensitive) >= <=; unknown column is a usage error |

**Missing values.** A numeric, date or --where filter that is set but whose value is missing never passes silently:
--if-missing drop (default) filters the record with reason missing:<field>; --if-missing keep keeps it and writes
missing:<field> into notes. A filter that is not set ignores missing values. Inventory filters need --inventory; a
record not in the inventory is filtered with inventory:accession_not_in_inventory.

## 4. Best assembly per species

rank_key (dlcore) orders the assemblies of one species, best first. Its first six elements are exactly
core.representative's rule, so --best-per-species picks the same assembly the inventory marks
representative_derived (tested): nuclear genome (not a mitogenome-only entry) > not alternate haplotype > RefSeq
"reference genome" > assembly level (complete > chromosome > scaffold > contig) > contig N50 (kb, 0.1 kb resolution)
> newer release date. Ties are broken by scaffold N50, RefSeq over GenBank and the accession, so the order is total and
reproducible. Ranks are computed after pairing, so a GCA/GCF twin does not take two places. filter_reasons.tsv shows
rank_in_species and the key in words (nuclear=1;primary=1;reference=0;level=Chromosome;contigN50_kb=...).

Species = species from NCBI taxonomy (lineage); if the taxonomy lookup gives none, the first two words of the
organism name (taxonomy_source "name"). --max-per-genus is applied after the species cap, round-robin: the best
assembly of each species first (species ordered by their best assembly's rank key), then second assemblies, so a genus
cap keeps as many species as possible. Records without a genus are not genus-capped (note genus_unknown:not_capped).

## 5. Direct connection

Downloads must not go through the Clash/Mihomo proxy. The script builds its urllib opener with ProxyHandler({}) (no
proxy, whatever the environment says), and runs the datasets CLI with every *_proxy variable removed and NO_PROXY=*.
--allow-proxy is the only way to use a proxy; there is no automatic fallback. --direct-check runs
'direct-download check' first and stops with exit 4 if DIRECT is not possible. For proof (socket monitoring), wrap the
run: direct-download run --log-dir LOG -- python3 genome_download.py ...

## 6. Exit codes and machine-readable output

0 all selected assemblies complete; 1 some failed, some listed accessions were not found, or a --mito fetch failed; 2 usage error;
3 metadata (NCBI query) error; 4 direct-connection check failed. run_summary.json holds argv, counts, plan, failed
and not_found lists and the exit code; manifest.json is the state for the next run. Output names are fixed, so
Snakemake can use manifest.json or run_summary.json as the rule output (examples/Snakefile).

## 7. Known limits

- Not run against ncbi-genome-download or genome_updater; the README comparison is from their documentation.
- NCBI FTP (assembly_summary.txt) is not used: no FTP-only files (e.g. *_rm.out, *_wgsmaster.gbff, assembly_stats.txt
  separately), and no GTDB taxonomy (genome_updater has it).
- BUSCO exists only for RefSeq-annotated assemblies, CheckM mostly for prokaryotes: a --min-busco run on GenBank-only
  eukaryotes drops nearly everything unless --if-missing keep.
- Changing --rename, --layout or --gzip does not rename files already in the manifest; it applies to new and updated
  assemblies (use a new output directory to re-lay out).
- The species used for caps is NCBI's; a different classification (e.g. WoRMS columns of the inventory) is not used
  for caps.
- An accession given with a version that is not the latest is downloaded as given (versions all is the default for
  lists); --versions latest drops it instead (the current accession is not added automatically).
- The datasets CLI engine failed with TLS handshake timeouts on this machine under direct-download (TROUBLESHOOTING E3);
  the default http engine is the tested one.
- Rehydration through fetch_h URLs relies on undocumented Datasets behaviour (Content-Encoding gzip, E4).
