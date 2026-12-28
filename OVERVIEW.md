# Making sense of the inventory

This is the curated guide to the catalog: what to use first for each Eradication Program and research track, how commercial licensing lands for a for-profit company, and where the confirmed public data gaps are. Live counts live in [`stats.json`](stats.json) and the auto-generated snapshot in [`README.md`](README.md); per-dataset detail is in [`index.json`](index.json). For programmatic access and adding newly verified cohorts directly to `main`, start with [`AGENTS.md`](AGENTS.md).

## Active human programs

See the [human oncology review](collections/human-oncology/README.md) for linked clinical and molecular evidence, source checks, and cases of shared participants or specimens.

### Human Small Cell Lung Cancer (`EP-001-HUMAN-SCLC`)
- **`chan-2021-sclc-scrna`** — HTAN MSK human SCLC single-cell atlas (21 SCLC + 24 LUAD + 4 normal lung, ~155k cells, 11 CELLxGENE `.h5ad` objects, **CC BY 4.0** commercial-safe); resolves tumor-intrinsic DLL3/SEZ6/B7-H3/MHC-I vs stromal/myeloid compartments.
- **`sclc-ucologne-2015`** — George et al. *Nature* 2015 (120 WGS + 81 bulk RNA-seq, cBioPortal + GEO `GSE69091`; license unverified).
- **`sclc-uc-2024`** — George et al. *Nature* 2024 (160 longitudinal pre-/post-therapy SCLC samples across 65 patients; note institutional overlap with `sclc-ucologne-2015` when computing `N_eff`).
- **`asclc-msk-2024`** — Rekhtman et al. *Cancer Discov* 2024/2025 (31 atypical RB1/TP53-proficient SCLC; **CC BY-NC-ND 4.0 — non-commercial/no-derivatives**).
- **Normal-tissue safety baselines:** **`gtex`**, **`hpa`** (Human Protein Atlas IHC), and **`hla-ligand-atlas`** (CC0 benign immunopeptidome).

The [TumorMiner archive](https://doi.org/10.5281/zenodo.18343141) links to 235 expression specimens. Use patient-level splits and keep source site, prior treatment and preservation method visible. In the Chan CELLxGENE release one of 11 files contains primary observations. Its 147,137 rows span several diagnoses.

### Microsatellite-stable colorectal cancer (`EP-003-HUMAN-MSS-CRC`)

- **Clinical endpoints.** Start with `rectal-msk-2022` for treatment-response eligibility. Confirm the specimen link before adding the RNA subset `geo-gse209746-rectal-msk-rna`.
- **Cell state and location.** Use `pelka-2021-crc-scrna-gse178341` for MMR context and `moorman-2024-mss-crc-metastasis-plasticity` for primary and metastatic specimens. The latter shares a study with `crc-hta8-htan-2024`.
- **RNA and measured HLA evidence.** Read `geo-gse312236-crc-hla-rna`, `courcelles-2026-crc-mss-msi-hla` and `pmc-13254395-crc-rna-protein-join` together. All three refer to one study.
- **Spatial recurrence context.** Pair `zenodo-13901180-stage-iii-crc-imc` with `pmc-11973205-crc-imc-clinical`. Preserve unresolved MSI status and check duration of follow-up.
- **Controls.** Keep healthy donor tissue, histologically adjacent tissue, inflamed bowel and model systems separate. A pMMR label and an MSS assay result should retain their distinct measurement methods.

## Archived comparative program

### Canine Mast Cell Tumor & Comparative Oncology (`EP-002-DOG-MCT` / `G2-CANINE-DLA`)
- **`icdc`** (and its studies), **`dog10k`**, **`canfam31`**/**`uu-cfam-gsd`**, **`ipd-mhc`** — canine reference and cohort backbone.
- **`pxd074485`** — primary canine tumor immunopeptidomes that also map to human HLA records. (The ten-allele cell-line atlas **`canine-dla88-immunopeptidome-atlas`** awaits public release and license review.)
- **`geo-gse238110-canine-osa-rnaseq`**, **`canine-sctcr-2024-prjna742469`**, **`catch-histology`** — canine tumor expression, TCR repertoire, and histopathology.

## Start-here picks by shared research track

### Presentation — which peptides a tumor displays
The spine is experimental immunopeptidomics (peptides eluted from MHC and read by mass spec), not predicted binding.
- **`iedb`**, **`cedar`** — curated epitopes and cancer epitopes (CC BY; bulk + API).
- **`hla-ligand-atlas`** — benign/normal-tissue immunopeptidome, the self-filter (CC0).
- **`systemhc-atlas`**, **`sarkizova-2020-monoallelic`**, **`abelin-2017-monoallelic`** — mono-allelic ligandomes anchoring allele-specific motifs.
- **`mhcflurry2-training-data`**, **`bigmhc-training-data`**, **`netmhcpan41-training-set`** — model training/eval sets (verify per-dataset licenses).

### Recognition — which displayed peptides a T cell engages
- **`vdjdb`** (CC BY-ND), **`mcpas-tcr`**, **`iedb-tcr`** — curated TCR–epitope pairs.
- **`10x-tcr-pmhc-dextramer`** — large paired specific/negative TCRs (CC BY, clean).
- **`dash-2017-tcrdist`**, **`glanville-2017-gliph`** — foundational paired-specificity sets.
- **`tchard`** — aggregated TCR–pMHC (non-commercial).
- Structure: **`stcrdab`**, **`tcr3d`**, **`atlas-tcr-pmhc`** (TCR–pMHC complexes + affinity).
- Canine: **`canine-sctcr-2024-prjna742469`** — purpose-built dog TCR set (no epitope labels).

### Design — engineering recognition against a verified target
- **`rcsb-pdb`** (CC0) and **`alphafold-db`** (CC BY) — experimental + predicted structure ground truth.
- **`uniref`**, **`bfd`**, **`esm-atlas`**, **`openproteinset`** — sequence/structure corpora.
- **`stcrdab`**, **`tcr3d`**, **`hla3db`**, **`pandora-templates`** — pMHC/TCR–pMHC structural sets.
- **`skempi2`**, **`ab-bind`**, **`ppb-affinity`** — binding-affinity-on-mutation data.
- **`oas`** — >1B antibody sequences (CC BY).

## Licensing, for a for-profit company
Always check `commercial_use` in [`index.json`](index.json) (live totals in [`stats.json`](stats.json)) and verify source terms before ingestion:
- **Clean anchors (CC0 / CC BY / MIT / Apache):** PDB, AlphaFold DB, IEDB, CEDAR, MHCflurry, HLA Ligand Atlas, 10x dextramer data, OAS, UniRef, `chan-2021-sclc-scrna` (CELLxGENE).
- **Restricted — do not train/redistribute commercially without checking:** `asclc-msk-2024` (CC BY-NC-ND), `vdjdb` (CC BY-ND), `tchard` (NC), `mhc-motif-atlas` (NC), `peptideatlas` (NC), `netmhcpan`/`mixmhcpred` (academic / separate commercial license), KEGG (paid), CIBERSORT/LM22 (NC), several spatial-pathology sets (PANDA, PanNuke, TIGER, BACH).

## Confirmed public data gaps
1. **Canine presentation is DLA-88 only.** No other class I locus, no class II at scale.
2. **No epitope-labelled canine TCRs.** No dog VDJdb/McPAS; only unlabeled repertoires and one small paired single-cell set.
3. **No DLA breed allele-frequency resource** and no IMGT-grade canine germline V(D)J.
4. **Canine reference fragmentation:** split across CanFam3.1 / CanFam4 / ROS_Cfam / Tasha assemblies; pipelines must pin one and lift over.
5. **Human SCLC paired longitudinal single-cell & tumor-intrinsic immunopeptidomics:** bulk SCLC cohorts confound tumor vs stromal MHC-I; expanding single-cell and primary MS-eluted SCLC cohorts in `catalog/` directly unblocks `EP-001-HUMAN-SCLC`.
