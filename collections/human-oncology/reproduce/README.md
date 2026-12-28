# Reproduce the human oncology source checks

Run these commands from the repository root. Use Python 3.11 or later with NumPy, h5py, openpyxl and defusedxml. Keep assertions enabled. Use a separate working directory for downloads and outputs. The expression inputs below are pinned to the bytes distributed by CZ CELLxGENE Discover. The scripts verify content before reading a file.

## Check the original colorectal tissue sections

Use Python 3.11 or later with NumPy, h5py and SciPy. The input manifest pins 29 full files to SHA-256 digests. Budget 2.5 GB of disk space. The four NDPI and five additional ZIP prefixes are audit records only. No analysis code from the source archives is executed.

```bash
review=collections/human-oncology
tool=$review/reproduce/spatial
python3 -B "$tool/reconcile.py" --space-ranger work/zenodo --atlas work/atlas --out work/tissue --fetch
python3 -B "$tool/map_index.py" --root work/tissue
python3 -B "$tool/verify.py" --root work/tissue
python3 -B "$tool/feature_checks.py" --root work/tissue
for table in sections pathology comparisons features
do
    cmp "work/tissue/cms-$table.tsv" "$review/cms-$table.tsv"
done
python3 -B "$tool/query.py" --root work/tissue MITD1 ENSG00000289007 --eligible --by-label
python3 -B "$tool/query.py" --root work/tissue TBCE --spots --section S01A
```

Match barcodes within each section. Both HDF5 and Matrix Market forms are checked before linking the filtered matrix to its raw counterpart. `spatial.h5` holds compressed feature-major integer counts in each section. `features.tsv.gz` supplies original and atlas IDs and labels. `spots.tsv.gz` records zero-based row positions, geometry, the pathology label and available CMS scores. Tissue images are unmodified. The query separates ambiguous exact labels by stable ID. A feature that is absent from both lists is marked unavailable. Rebuild `map-index.json.gz` with the HDF5 file, since its byte offsets depend on the storage layout.

The verification step reads the generated counts back without SciPy. It checks row totals, coverage, categories, spot geometry, image hashes, the display examples and total variation as one minus the sum of the smaller gene shares. It also verifies that the index belongs to the local count file. See [definitions](../TABLES.md#original-crc-tissue-sections) and [credit](spatial/provenance.json).

## Check GEO arrays and repeated measurements

```bash
set -e
root=collections/human-oncology
work=$(mktemp -d)
python3 -B "$root/reproduce/arrays.py" "$root/array-inputs.tsv" "$work/cache" "$work/arrays" --fetch
python3 -B "$root/reproduce/raw_arrays.py" "$root" "$work/cache" "$work/arrays" --fetch
for file in "$work"/arrays/array-*.tsv; do cmp "$file" "$root/$(basename "$file")"; done
```

The first command downloads 518,226,787 compressed bytes and checks all 21 processed matrices. The second streams 9,534,453,760 TAR bytes, validates their hashes and compares the CELs without extracting files to disk. Omit `--fetch` with local originals under `cache/GSE.../` including `GSE..._RAW.tar` for each of the five archives. File access is public at review time. GEO dataset reuse terms remain unverified.

## Reconcile supplementary GEO tables

Use the following in Bash. The [manifest](../geo-join-inputs.tsv) specifies 729,689,930 input bytes including a single compressed header prefix. The 6.18 billion raw UMI entries are read row by row. Allow several minutes for the scan. The assay records stay in the private working directory. Only aggregate checks are saved as review tables.

```bash
set -e
root=collections/human-oncology
work=$(mktemp -d)
python3 -B "$root/reproduce/geo_joins.py" --cache "$work/cache" --out "$work/joins" --fetch
for file in "$work"/joins/geo-join-*.tsv; do cmp "$file" "$root/$(basename "$file")"; done
```

The script verifies each listed digest before use. To reuse the cache, omit `--fetch`. The normalized GSE131907 server must support HTTP byte ranges for a fresh download. See [table definitions](../TABLES.md#linking-supplemental-measurements-to-geo-records) for label rules.

## Rebuild the protein panels

```bash
set -e
root=collections/human-oncology
tools="$root/reproduce/proteomics"
work=$(mktemp -d)
mkdir "$work/output"
cp "$root"/protein-{raw,inputs,projects}.tsv "$work/output/"
python3 -B "$tools/acquire.py" "$work/cache" --sources "$root" --plan
python3 -B "$tools/acquire.py" "$work/cache" --sources "$root" --all
for task in design checks quantify; do
    python3 -B "$tools/$task.py" "$work/cache" "$work/output" --sources "$root"
done
python3 -B "$tools/verify.py" --root "$work/output" --report "$work/output" --originals "$work/cache"
python3 -B "$tools/lfq.py" --root "$work/output" --build-from "$work/cache"
for file in "$root"/protein-*.tsv; do cmp "$file" "$work/output/$(basename "$file")"; done
python3 -B "$tools/query.py" --root "$work/output" --positive-only MITD1
```

Use Bash. The 69 selected files and archive members occupy 2,007,272,310 bytes before building. PRIDE download servers must support byte ranges for the five archives. Transfer volume includes compressed member ranges, ZIP directory reads, overhead and retries. A provider digest at archive level is metadata only. The script verifies selected member sizes, CRC and SHA-256. Complete downloads also require a matching SHA-1 when available. Keep the cache private. To replay from existing inputs, replace `--all` with `--offline`.

Read [the guide](../PROTEOMICS.md) for expected results and caveats. Two-dimensional arrays in `protein.h5` use matrix names as keys. The gzipped feature table contains zero-based HDF5 row indices and one-based source rows. The channel table indexes the columns. `verify.py` checks canonical little-endian float64 digests and independently recalculates the eight grouped panels. `lfq.py` creates and checks a parallel positive-only summary with the same row order. Leave out `--build-from` to check an existing summary.

The query uses exact case-sensitive labels and semicolon-delimited members. It also recognizes accession fields in sp or tr pipe-delimited identifiers. Use `--all` to include repeated measurements, initial processing passes and QC, `--include-flags` to include flagged feature rows, or `--matrix` to request one specific matrix. Default LFQ results preserve zeros. `--positive-only` applies only to LFQ data.

## Replay the literature screen

```bash
root=collections/human-oncology
work=$(mktemp -d)
python3 -B "$root/reproduce/literature.py" "$work/input" "$work/output" --sources "$root" --fetch
for file in "$work"/output/literature-*.tsv; do cmp "$file" "$root/$(basename "$file")"; done
```

Omit `--fetch` for a fully local replay. The script uses the standard library and the supplied registry citation table. A source cache follows `file_key` in `literature-inputs.tsv`. Live PubMed and Europe PMC records can change, including citation counts and order. A changed byte stops this pinned replay. Keep a new search snapshot separate if updating and refresh the exclusion list, version links and alerts. Only public identifiers, counts and provenance are included in the repository.

## Rebuild the topic index

Save the public [Genome Gazing index](https://conjectures.claude.com/genome-gazing) as original HTML. The checker verifies its digest, extracts the 270 navigation titles, assigns broad retrieval tags and checks the page IDs against the screen. It preserves the four separately verified title prefixes and the 26 curated topics. A different HTML edition requires review before comparison.

~~~bash
root=collections/human-oncology
python3 "$root/reproduce/conjecture_index.py" ../genome-gazing.html "$root/conjectures.tsv" ../tags.tsv
cmp "$root/conjecture-topics.tsv" ../tags.tsv
~~~

## Reconcile the GSE60052 columns

Use the two public GEO gzip files listed in [jiang-files.tsv](../jiang-files.tsv) with their original names. Confirm current provider terms. The script checks SHA-256 before parsing, requires unique matches, reconciles the two tissue fields and validates every numeric value. It writes column ordinals and tissue labels only.

```bash
root=collections/human-oncology
python3 "$root/reproduce/gse60052.py" ../geo-files ../jiang-columns.tsv
cmp "$root/jiang-columns.tsv" ../jiang-columns.tsv
```

## Rebuild one SCLC study

This example requests two files totaling 20,419,308 bytes. The first file contains blood cells and the second includes cells from a thoracic lymph node. The two versions map to one catalog record.

```bash
src=collections/human-oncology/reproduce/expression
work=../oncology-rebuild
python3 "$src/acquire.py" "$work/raw" --catalog cellxgene-sclc-node-immune --out "$work/results"
python3 "$src/aggregate.py" "$work/raw" "$work/results" "$work/results/sources.json"
python3 "$src/verify.py" --root "$work/results" --raw "$work/raw"
python3 "$src/donor_support.py" "$work/raw" "$work/results" --single
python3 "$src/verify_support.py" --root "$work/results" --raw "$work/raw"
python3 "$src/query_expression.py" MITD1 --root "$work/results"
```

The two matrices yield 28 groups, 4,069 retained cells and 400,304 feature-by-group measurements. Ten groups support the equal-donor summary. A symbol can return several distinct feature IDs. Query a stable ID to distinguish them. The status `not_in_matrix` means the feature column is absent. A feature with zero detected rows is present but has no positive count in that group.

## Select another source

* Use [the main manifest](expression/sources.json) for the first 56 versions and [the reference manifest](expression/reference/sources.json) for the other 93 versions. The latter includes the colorectal atlas. Supply `--panel reference` to the acquisition script for these files. Choose by `--version` or by `--catalog`. An explicit `--all` selects the full panel. Add `--plan` to inspect the size without writing or downloading.
* The complete set of 149 source files occupies 126,607,638,165 bytes. Allow additional space and memory for the output and temporary files. Each subset needs its own output root. To use the query tool's `--all` option, keep main results in `results` and reference results in `results/reference`. The 149 source versions are distinct. Cohorts can still overlap across versions.
* The [stratified manifest](expression/stratified/sources.json) reuses 12 files from the main panel with additional assay, tissue or specimen groupings. Pass `--panel stratified` and save under `results/stratified`. These observations overlap the main results. Reconcile complete results with `python3 "$src/verify_strata.py" --root "$work/results"`.
* After building both main and reference results, run `python3 collections/human-oncology/reproduce/conjecture_features.py --root ../oncology-rebuild/results --out ../oncology-rebuild/features.tsv` to regenerate [exact gene coverage](../conjecture-features.tsv).

Group counts use primary data only. Where supplied, the atlas matrix-type field must say raw counts. Spatial summaries use tissue spots and exclude unassigned or excluded annotations. Individual observations are grouped by tissue, disease and annotation plus the source-specific `strata` fields. Groups require at least ten observations. The output stores the sum of source counts, number of positive observations and number of donor labels with at least one positive observation per feature. Missing donor labels cannot establish donor support.

The second pass retains donor labels with at least ten observations in that group. At least three such labels are required. The equally weighted estimate is the mean of the individual detection fractions. It can differ from the fraction among all retained observations because some donors contributed many more cells. Spatial spots have no donor-level support statistic here. Repeated donor labels across groups do not supply independent replications.

## Rebuild two colorectal comparisons

The [Marteau et al. atlas](https://doi.org/10.1016/j.ccell.2025.12.003) requires a 30,875,155,333-byte input file. These scripts can run independently of the main panel. They export aggregated counts and no donor identifiers.

```bash
tools=collections/human-oncology/reproduce
work=../oncology-rebuild
v=4a8b9568-965e-46b8-a427-baab6bf018e5
python3 "$tools/expression/acquire.py" "$work/raw" --panel reference --version "$v"
python3 "$tools/atlas.py" "$work/raw/$v.h5ad" "$work/atlas"
python3 "$tools/paired_mss.py" "$work/raw/$v.h5ad" "$work/atlas"
python3 "$tools/paired_mss.py" "$work/raw/$v.h5ad" "$work/atlas" --liver
python3 "$tools/query_paired.py" --root "$work/atlas" --verify
python3 "$tools/query_paired.py" --root "$work/atlas" MITD1 --liver --min-pairs 5
```

The paired output stores one positive-count fraction for each feature averaged across donor labels in each arm, the mean within-donor difference, its sample standard deviation, counts of increases and decreases and pooled positive-cell counts. A tie contributes to neither direction. The default difference is tumor minus normal. The liver difference is liver metastasis minus colorectal tumor. These are specimen comparisons. They do not estimate causality or establish protein expression.

The [atlas summary](crc_atlas_summary.json), [tumor and normal summary](paired_mss.json) and [liver summary](paired_liver.json) record selection totals and the source checksum. See [eligibility rules](../TABLES.md). Where permitted, use the Borràs workbook ending in MOESM2 and Qi workbook ending in MOESM7 from [the supplement manifest](../supplement-files.tsv) as the second and third arguments to `verify_atlas_sources.py`, following the atlas path. The [expected output](crc_atlas_sources.json) contains only aggregate checks.

## Expression attribution

The expression sources are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) via [CZ CELLxGENE Discover](https://cellxgene.cziscience.com/). Each manifest gives the study citation, collection, dataset, version, original URL, terms and checksum. Retain those credits, the license and notice that the source data were filtered, grouped, summed and converted to detection summaries. The original investigators and distributor do not endorse these transformations. Other repositories and linked article supplements can have different conditions.

## Rebuild a reference dataset

The following examples use a common directory outside this checkout. The [reference downloader](acquire_reference.py) works with the Python 3.11 standard library. Use `--plan` for an estimate or `--check-only` for a local integrity check. Existing files must match the pinned bytes. If the provider updates a file, these checks stop. Review any replacement and keep a separate release manifest.

```bash
tools=collections/human-oncology/reproduce
work=../oncology-rebuild
mkdir -p "$work"
```

### Human Protein Atlas

```bash
python3 "$tools/acquire_reference.py" atlas "$work/hpa" --all
python3 "$tools/atlas/load.py" --root "$work/hpa" --output "$work/hpa.sqlite"
```

This downloads the 17 [Human Protein Atlas](https://www.proteinatlas.org/) primary files in the 26.0 snapshot, including 11 label tables. The [manifest](atlas/source_files.tsv) lists file URLs, attribution and additional files subject to review. The loader checks the archive digests, widths and [coverage counts](atlas/validation.json) and derives the number scored for each cancer and gene. Use the Ensembl ID for joins. The ten external-source files are excluded from the downloader. Where reuse permits, the cell-line register named `rna_cell_lines.tsv.zip` can be supplied to `atlas/model_link.py` as shown below. Keep the [source credits](https://www.proteinatlas.org/about/licence) and study-specific citation with any derivatives.

### DepMap models

```bash
python3 "$tools/acquire_reference.py" models "$work/raw-models" --all
python3 "$tools/models/build_models.py" "$work/raw-models" "$work/models"
python3 "$tools/models/verify_models.py" --root "$work/models" --raw "$work/raw-models"
python3 "$tools/models/reconcile.py" --root "$work/models"
python3 "$tools/models/query_models.py" MITD1 --cohort SCLC --release 24Q4 --root "$work/models"
```

The [23 inputs](models/files.tsv) require 3,313,919,722 bytes. Allow additional space for the 1.27 GB HDF5 output and at least 4 GB of free RAM for the release comparison. Run the reconciliation step before querying. It creates the identifier flags. The independent `--raw` check compares all 329,222,216 values with the original CSVs. All-gene expression uses default profiles unless `--all-profiles` is specified. A model without an assay and an absent feature have separate status values. Use `--matrix coding_rna` or `--matrix absolute_cn` to select the other views.

Broad Institute, DepMap releases [24Q2](https://doi.org/10.25452/figshare.plus.25880521.v1) and [24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts select fields, reformat numeric tables, link profiles to laboratory models and compare labels, assays and release values. Cite the relevant release. Interpreting genetic signatures requires the provider's definitions. Neither the model roster nor the profile table estimates clinical prevalence.

Optional comparison with the HPA register, after checking third-party terms and obtaining that file separately.

```bash
python3 "$tools/atlas/model_link.py" "$work/rna_cell_lines.tsv.zip" "$work/model-links.tsv" --registry "$work/models/model_registry.tsv"
cmp "$work/model-links.tsv" "$tools/../hpa-model-links.tsv"
```

### NCI, GEO and model identity

Review [the source terms and filtering discrepancy](../TABLES.md#nci-lung-cancer-panel) first. Use the model registry from the DepMap step above. The NCI audit needs a private local cache with about 665 MB of input files. The optional fetch includes older editions used to verify historical labels. The archive reader never extracts provider paths.

~~~bash
python3 "$tools/nci/acquire.py" "$work/nci-raw" --fetch
python3 "$tools/nci/acquire.py" "$work/nci-raw"
python3 "$tools/nci/audit.py" "$work/nci-raw" "$work/nci-results" --registry "$work/models/model_registry.tsv"
for table in response epic labels depmap matrices mirna
do
    cmp "$work/nci-results/nci-$table.tsv" "$tools/../nci-$table.tsv"
done
~~~

The API hashes pin the actual Cellosaurus responses, including additional search results. If a later release changes a response, use a new review directory and check the new associations. Matching a molecular profile to a second copy of itself is a provenance check.

### PRISM response panels

The Broad DepMap team, Steven Corsello, Mustafa Kocak and Todd Golub released [19Q4](https://doi.org/10.6084/m9.figshare.9393293.v4) and [20Q2](https://doi.org/10.6084/m9.figshare.20564034.v1) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [manifest](response/files.tsv) links the rights and files for each release. This derivative filters laboratory models, links DepMap labels, compares repeated measurements and preserves the published viability and curve values. The original matrices include failed identity checks and technical controls. Use the filtered panel and read [the exceptions](../TABLES.md) before comparison.

After the model build above, run the following commands. The raw inputs need 2.20 GB. The ZIP needs about 755 MB. The HDF5 panel uses the original treatment and model order within each selected matrix.

```bash
python3 "$tools/acquire_reference.py" prism "$work/prism-raw" --all
python3 "$tools/response/pack.py" "$work/prism-raw" "$work/prism.zip"
python3 "$tools/response/screen.py" "$work/panel" --archive "$work/prism.zip" --registry "$work/models/model_registry.tsv"
python3 "$tools/response/verify.py" --root "$work/panel" --archive "$work/prism.zip"
python3 "$tools/response/query_response.py" cisplatin --release 20Q2 --screen secondary --cohort SCLC --root "$work/panel"
```

The independent CSV reader rechecks 1,746,024 panel positions and 101,141 selected curve records. The query returns original replicate-collapsed log₂ fold changes. It includes missing positions, laboratory identifiers and historical group labels. Use `--observed-only` to omit missing positions. An assay concentration is not a clinical dose.

### Population summaries

```bash
python3 "$tools/acquire_reference.py" gwas "$work/gwas" --volume Structural-variation.zip
python3 "$tools/gwas/verify_volumes.py" "$work/gwas" --volume Structural-variation.zip
python3 "$tools/gwas/extract_region.py" "$work/gwas" GCST90925292 GRCh38 1 100005000 100005000
```

The example rebuilds one ZIP with eight [NHGRI-EBI GWAS Catalog](https://www.ebi.ac.uk/gwas/) files totaling 12,833,646 original bytes. See the [CC0 file manifest](gwas/verified-files.tsv) for volume names and cite the original studies. Select a single unmodified file with `--id GCST90297735`. For this source `--all` stores the 98 original files separately. Use `--volume` for ZIP input to the verifier, regional extractor and full scan. Do not request the other 34 studies from this screen through this tool. The [rights table](../gwas-review.tsv) explains the respective terms.

The ZIP wrapper and timestamps can vary. The verifier matches each original byte count, provider MD5, SHA-256, header, row count and provenance. [Chromosome labels and ranges](gwas/chromosome_coverage.tsv) preserve the provider's notation. The extractor checks the requested assembly, uses literal chromosome labels and scans the entire original before returning matching lines. It includes intervals overlapping either endpoint and makes no coordinate conversion. For the complete [coordinate audit](../gwas-coordinates.tsv) use all volumes and a C++17 compiler with floating-point `from_chars` support.

```bash
for name in $(cut -f3 "$tools/gwas/verified-files.tsv" | tail -n +2 | sort -u)
do
    python3 "$tools/acquire_reference.py" gwas "$work/gwas" --volume "$name" || exit 1
done
g++ -O2 -std=c++17 "$tools/gwas/scan_columns.cpp" -o "$work/scan_columns"
python3 "$tools/gwas/scan_volumes.py" "$work/gwas" "$work/scan_columns" "$work/coordinates"
cmp "$work/coordinates/coordinate_checks.tsv" "$tools/../gwas-coordinates.tsv"
cmp "$work/coordinates/chromosome_coverage.tsv" "$tools/gwas/chromosome_coverage.tsv"
```

### ClinicalTrials.gov aggregate results

The [result manifest](clinical/manifest.json) covers 1,210 distinct study identifiers. The [interventional](clinical/registry_queries.json) and [observational](clinical/observation_queries.json) searches record the query parameters and page checks. ClinicalTrials.gov, U.S. National Library of Medicine. Retrieved 28 December 2026. Data are submitted by study sponsors and investigators. The scripts extract and reorganize public, group-level results and study metadata. Preserve the retrieval date, source and notice of changes under the [registry terms](https://clinicaltrials.gov/about-site/terms-conditions).

```bash
python3 "$tools/clinical/acquire.py" "$work/clinical-cache"
python3 "$tools/clinical/acquire.py" "$work/clinical-cache" --check-only
python3 "$tools/clinical/normalize.py" "$work/clinical-cache" "$work/clinical.sqlite"
```

This step can take several minutes. Reuse an existing cache whenever available. The 361 single-study snapshots have complete HTTP response digests. For 849 additional studies the scripts verify the entire batch before checking the canonical serialized record. An updated study or API response can prevent historical replay. The scripts decline to mix new data with the dated release. The database contains 9,420 outcome definitions, 63,206 outcome measurement rows and 42,920 denominators. Select the correct outcome and class before interpreting a group. Blank results are not evidence of zero events.

To reproduce the study screens, use a new output directory and a separate cache for the search pages. Omit `--fetch` to require all pages to be present. Both exports are compressed TSV files. The outcome check reads the normalized database above in read-only mode.

~~~bash
python3 "$tools/clinical/register.py" "$work/pages" "$work/screen" --fetch
python3 "$tools/clinical/outcome_checks.py" "$work/clinical.sqlite" "$work/screen/observation_register.tsv.gz" "$work/checks"
cmp "$work/checks/outcome-checks.tsv" "$tools/../outcome-checks.tsv"
cmp "$work/checks/observational-studies.tsv" "$tools/../observational-studies.tsv"
~~~

### Registry citations and protocol files

The [input manifest](../registry-inputs.tsv) records the exact ClinicalTrials.gov, Europe PMC MED and NCBI PubMed queries. Use a private working directory for cached API responses. The first command makes 493 requests when run with an empty cache. Checksum validation stops if a provider changes a response. The tables in the collection remain usable offline.

~~~bash
python3 "$tools/clinical/check_sources.py" "$work/registry"
python3 "$tools/clinical/publications.py" "$work/registry" "$work/review"
for part in sharing references publications notices
do
    cmp "$work/review/registry-$part.tsv" "$tools/../registry-$part.tsv"
done
~~~

For an optional document integrity check, run the following command after consulting the provider's terms. It covers the 88 full files and the first 2,048 bytes of the other 978 protocol and analysis-plan files. Files flagged for consent are skipped. None of the PDFs is redistributed here.

~~~bash
python3 "$tools/clinical/check_sources.py" "$work/registry" --mode documents
~~~

Append `--offline` to either source check to require previously downloaded files. Read `pdf_nct_match` as a text extraction check only. To repeat that check, use Poppler's `pdftotext -layout -enc UTF-8`, remove whitespace, uppercase the resulting text and search for the NCT ID. PDF extraction can differ by Poppler version.

### GDC RNA and reverse phase protein arrays

Results draw on the National Cancer Institute's [Genomic Data Commons](https://gdc.cancer.gov/) release 46.0. Acknowledge the specific contributing programs in [the manifest](../gdc-projects.tsv), including [The Cancer Genome Atlas](https://www.cancer.gov/ccg/research/genome-sequencing/tcga), CPTAC-2, HCMI-CMDC, PE-CGS COPECC and Exceptional Responders, and the participants who contributed. For the cBioPortal case annotations cite [TCGA, 2012](https://doi.org/10.1038/nature11252) and [Vasaikar et al., 2019](https://doi.org/10.1016/j.cell.2019.03.030). Check [GDC policies](https://gdc.cancer.gov/access-data/data-access-policies) and source-specific rights. Do not attempt identification or share a working cache. Public file IDs and checksums are included. The extracted case and sample links remain local to the build.

Python 3.11 or later, NumPy, pandas and h5py are sufficient. The first step fetches 54 metadata inputs. The next also obtains the 1,726 public TSVs with checksum checks. The scripts reuse the private cache and stop on changed content. Keep Python assertions enabled.

~~~bash
python3 "$tools/gdc/acquire.py" "$work/gdc-cache" --metadata-only
python3 "$tools/gdc/acquire.py" "$work/gdc-cache"
python3 "$tools/gdc/build.py" "$work/gdc-cache" "$work/gdc"
python3 "$tools/gdc/verify.py" "$work/gdc" --cache "$work/gdc-cache"
python3 "$tools/gdc/query.py" MITD1 --root "$work/gdc" --msi MSS --paired
python3 "$tools/gdc/query.py" AGID00001 --root "$work/gdc" --msi MSS --assay rppa --matched
~~~

The build uses RNA tpm_unstranded and the reported RPPA protein_expression. First average available files per sample, then samples of the same role per case. A paired result is a within-case difference between the two role means. A same-sample comparison requires both assays on that sample. The clinical scope uses the three colorectal sites. The PE-CGS project has tumor tissue and primary descriptors without a sample type. It has its own unspecified group.

Means, medians and linearly interpolated quartiles weight contributing cases equally. Positive counts mean values above zero on the reported scale, or positive differences for paired results. RPPA zero has no universal biological threshold. For fewer than ten contributors, stored continuous summaries are NaN, the positive count is a placeholder zero and the query omits those statistics. The threshold is an analysis choice. It provides no guarantee of power. The independent numeric check reads every original file and recomputes all six statistics on all 1,643,364 reported feature and group combinations. Comparisons are descriptive. No adjustment for case mix, tissue composition or batch is implied.

### Recheck the slide and RNA overlap

These steps use the Python standard library. The first checks 54 GDC inputs and [ten slide inputs](../slide-inputs.tsv) and obtains missing metadata. The second repeats the counts and section summaries with independent in-memory SQL joins. It uses the assay entity paths and sample IDs directly. The cache contains person-level research keys. Keep it private.

~~~bash
python3 "$tools/gdc/slide_links.py" "$work/gdc-cache" "$work/slides" --fetch
python3 "$tools/gdc/verify_slides.py" "$work/gdc-cache" "$work/slides"
~~~

Omit the fetch flag to work offline. The comparison requires no image pixels or assay downloads. The GDC image files are external and subject to the same access and attribution policies.

### Verify the published slide sizes and formats

The [image header check](gdc/image_headers.py) uses the cached slide manifests from the overlap check. For each file it requires a partial response with the exact requested offsets and full size. The first 16 bytes identify the container and first image directory. Up to 2,048 bytes at that offset provide numeric tags. Only fields and digests are retained. This run makes 4,362 requests before retries, spaced at least 1.02 seconds apart.

~~~bash
python3 "$tools/gdc/image_headers.py" "$work/gdc-cache" "$work/headers.tsv"
python3 "$tools/gdc/image_headers.py" "$work/gdc-cache" "$work/replayed.tsv" --offline
cmp "$work/headers.tsv" "$work/replayed.tsv"
~~~

The replay must match the local run exactly. When comparing a new acquisition with [the published manifest](../slide-images.tsv), allow the two timestamps to differ. The provider MD5 is a reference for checking a future full transfer.

### Check selected study tables

Use [workbook-inputs.tsv](../workbook-inputs.tsv) to place authorized public source files in a private cache, preserving the indicated relative paths. You need Python 3.11 or later and openpyxl. The plasma row points to the article. Its named supplementary workbook includes sensitive clinical fields. The checker reads cached objects, refuses content changes, performs no downloads and exports aggregate counts only. Keep the original files private.

~~~bash
python3 "$tools/clinical/check_workbooks.py" "$work/workbook-cache" "$work/workbook-checks.tsv"
cmp "$work/workbook-checks.tsv" "$tools/../workbook-checks.tsv"
~~~

For the Dana-Farber cohort, the case prefix is shared by both specimen types. The clinicopathological individual ID matches the suffix of the cBioPortal patient ID after removing the literal study prefix. The script checks each pair, all three MSI categories including missing status and each mutation row. For the plasma cohort, train and validation refer to the literal sample-sheet labels. No reassignment or model fitting is performed.
