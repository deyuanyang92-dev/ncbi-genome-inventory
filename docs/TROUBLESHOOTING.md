# Troubleshooting — genome_download.py

Errors met while building and piloting genome_download.py (2026-11-30), with cause and fix. Add new ones at the end.

## E1. Taxon dataset_report with page_size 1000 returns truncated / invalid JSON
- Seen: curl of genome/taxon/562/dataset_report?page_size=1000 (E. coli, tens of thousands of assemblies) produced
  output that did not parse as JSON (the transfer timed out mid-page).
- Cause: very large pages are slow to generate; a client timeout cuts the body.
- Fix: genome_download.py uses page_size 500 with ncbi.Client retries; for huge taxa add --server-prefilter.

## E2. An older version is missing from an accession query
- Seen: genome/accession/GCF_000326865.1/dataset_report returned nothing although the accession exists.
- Cause: Datasets returns only current assemblies unless filters.assembly_version=all_assemblies.
- Fix: accession and inventory queries always send all_assemblies; --versions latest then drops status previous.

## E3. datasets CLI: "TLS handshake timeout" under direct-download
- Seen: datasets 18.16.0 (~/miniforge3/envs/ncbi_datasets) POST /datasets/v2/genome/dataset_report failed with
  "net/http: TLS handshake timeout", 4 of 4 attempts, all under direct-download run (monitor: DIRECT=1, PROXY=0).
  Reports: scratchpad probe/ddlog/.direct-download/run-20261130-16*.json of the build session.
- Same host, same time, curl --noproxy '*' and Python urllib: TLS in 0.16 s, HTTP 200.
- Cause: not found (Go TLS client vs. this network path); not a proxy problem (no proxy socket was opened).
- Fix: default engine is http (Datasets v2 REST via urllib, no proxy handler). --engine datasets remains available;
  if it hits this error, switch back to --engine http. Do not fall back to the proxy.

## E4. Rehydrated genome FASTA fails md5 (fetch_h returns gzip)
- Seen (pilot, --dehydrated): "md5 mismatch for .../GCF_000864765.1_ViralProj15476_genomic.fna: 385fca... != 4a205e...";
  the fetched file was 3052 bytes of gzip data ("original size 9357"), genomic.gff and protein.faa were fine.
- Cause: the fetch_h URLs in fetch.txt answer with Content-Encoding: gzip; urllib does not decode it, and md5sum.txt
  lists the md5 of the decoded file.
- Fix: download_url decodes the body when Content-Encoding is gzip (test_download_url_decodes_gzip_content_encoding).
  Rerun after the fix: both assemblies ok, the genome identical (cmp) to the hydrated download.

## E5. Test expectations that were wrong (no code change)
- GCA_000326865.1 counts as annotated: GenBank assemblies can carry submitter annotation (here JGI); --annotated
  looks at annotation_info, not at RefSeq.
- --species "Hirudo" selects the genus: names match whole leading words by design (documented in DOWNLOAD_DESIGN.md).
- CheckM options take a fraction or a percent (0.05 or 5 on the command line); Filters() itself takes fractions.
- urllib drops a ProxyHandler({}) from the opener (it has no *_open methods), so "no ProxyHandler with proxies" is the
  right check, not "an empty ProxyHandler is present".
