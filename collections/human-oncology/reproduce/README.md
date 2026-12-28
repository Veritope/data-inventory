# Reproduce the expression and paired specimen checks

Run these commands from the repository root. Use Python 3.11 or later with NumPy, h5py, openpyxl and defusedxml. Keep assertions enabled. Use a separate working directory for downloads and outputs. All matrix inputs are pinned to the bytes distributed by CZ CELLxGENE Discover. The scripts verify content before reading a file.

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

## Attribution

The expression sources are [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) via [CZ CELLxGENE Discover](https://cellxgene.cziscience.com/). Each manifest gives the study citation, collection, dataset, version, original URL, terms and checksum. Retain those credits, the license and notice that the source data were filtered, grouped, summed and converted to detection summaries. The original investigators and distributor do not endorse these transformations. Other repositories and linked article supplements can have different conditions.
