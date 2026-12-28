# G28 human promoter and proteome data

## Reconstructing a complete four-stage neural CAGE series

[The 48-library crosswalk](fantom5-neuron-runs.tsv) links FANTOM5 human iPS-to-neuron reverse-strand CTSS tracks to their original single-end Helicos CAGE runs. It contains public archive identifiers, technical labels, file locations and checksums. The line letters are local grouping labels. They are not participant identifiers or independent patient counts.

| Submission | Day 0 | Day 6 | Day 12 | Day 18 | Total |
|---|---:|---:|---:|---:|---:|
| DRA000991 | 3 | 0 | 0 | 0 | 3 |
| DRA002747 | 9 | 12 | 12 | 12 | 45 |
| Both | 12 | 12 | 12 | 12 | 48 |

An analysis restricted to the later submission misses one quarter of the baseline libraries. Three earlier records use the ontology code as the sample title. Match the code and CNhs ID from the experiment title with the original track metadata. The separator between them is an underscore for these earlier records and a period in the later submission. The matched study has 1,128,682,629 reported single-end tags, 33,689,647,417 bases and 19,174,009,166 compressed bytes. Source reports contain additional data outside this human selection.

The catalog entry `fantom5-neuron-induction-raw-48` points to both complete ENA TSV reports. The **download** field covers DRA000991 and the **API** field covers DRA002747. For the corresponding UCSC tracks see `fantom5-human-grch38-reprocessed7`. The two layers reuse biological material. One can be used to check the other. They cannot be counted as independent replication.

## Verification

The source reports were retrieved on 28 December 2026. Run `python3 collections/g28/verify_fantom5.py` from the repository root for offline checks. Add `--live` to verify all selected records against both ENA reports and the UCSC track table. The live check reads metadata only. Use the per-file MD5 for the compressed FASTQ before analysis. The file locations in the table were reconstructed from ENA's fastq_ftp field. Availability of an individual download can change.

| Field | Meaning |
|---|---|
| cage_id, ontology | FANTOM library and sample ontology labels |
| series, experiment, run | DDBJ submission, experiment and run accessions |
| line, day, rep | Analysis group, day of differentiation and replicate label |
| reads, bases | ENA read count and base count |
| fastq_bytes, fastq_md5 | Size and repository MD5 for the compressed file |
| fastq_https | ENA FASTQ location with HTTPS scheme |

Retain assembly, strand and library in all counts. A browser interval containing no features, a chromosome missing from a file, a failed network query and absence of measured RNA are different outcomes. Check mappability in X/Y-shared sequence and the behavior of nearby control intervals. The table contains no inferred participant characteristics. Keep human research results aggregate. Consult the source terms before reuse.

See the [FANTOM5 time-course article](https://doi.org/10.1126/science.1259418), [GRCh38 reprocessing paper](https://doi.org/10.1038/sdata.2017.107), [human track directory](https://hgdownload.soe.ucsc.edu/gbdb/hg38/fantom5/) and [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJDB1099).

## Human FANTOM5 tissues, primary cells and cell lines

[The atlas run table](fantom5-atlas-runs.tsv) joins 1,020 GRCh38 CAGE tracks to public raw libraries. It covers exactly the UCSC categories below. It excludes differentiation courses, including the 48 neural libraries above.

| UCSC category | Libraries | Archive reads | Compressed FASTQ bytes |
| --- | ---: | ---: | ---: |
| tissue | 188 | 6,058,965,855 | 107,459,574,511 |
| primaryCell | 563 | 17,792,333,129 | 288,456,418,098 |
| cellLine | 269 | 9,415,062,533 | 156,115,626,150 |
| **Total** | **1,020** | **33,266,361,517** | **552,031,618,759** |

Run the offline verifier from the repository root. The second command also compares all 1,020 rows to the UCSC hg38 track list and the four ENA reports.

~~~bash
python3 -B collections/g28/verify_atlas.py
python3 -B collections/g28/verify_atlas.py --live
~~~

Each row requires exact agreement on the CNhs library ID and ontology code. Eight codes occur twice. The 1,012 distinct codes are sample labels, and neither a label nor an accession identifies an independent participant. The tissue class includes pools and reference RNA. The cell-line class includes cancers. The metadata distinguish 963 hCAGE and 57 LQhCAGE libraries. Retain those labels when pooling counts.

The column definitions above also apply here. The atlas adds category and technology in place of line, day and replicate. For file validation, stream the compressed data from fastq_https and compare the received size and MD5 before counting results. The verifier checks archive claims and metadata only. This index does not package FASTQ data or assert a completed download of all 552 GB.

The linked record is [fantom5-human-raw-atlas-1020](../../catalog/functional-assay.yaml). Use the UCSC track metadata to match a tag-count file by CNhs identifier and strand. File naming conventions and hg19 and hg38 coordinates differ. Check local coverage in duplicated regions before interpreting a zero. Follow the original source terms.

## Four additional human differentiation courses

[This run table](fantom5-lineage-runs.tsv) matches 132 human FANTOM5 libraries to GRCh38 start tracks. The catalog entry is fantom5-human-nonneural-differentiation-132. All rows use hCAGE. Match on cage_id and ontology together. The time_label field preserves source labels. The minutes column puts day and hour labels on the same scale within each series.

| UCSC category | First and last samples | Times | Libraries | Sample codes |
| --- | --- | ---: | ---: | ---: |
| MSC_to_adipocyte_human | 0 minutes through day 14 | 15 | 38 | 38 |
| Preadipocyte_to_adipocyte | Days 4 through 12 | 3 | 12 | 12 |
| ES_to_cardiomyocyte | Days 0 through 12 | 13 | 38 | 38 |
| Embryoid_body_to_melanocyte | Days 0 through 41 | 14 | 44 | 42 |

Each time point has its own denominator. The preadipocyte course begins on day 4. Two day-12 melanocyte codes each have two public runs, for replicate labels 1 and 3. Retain both accessions but group those libraries before treating replicates as separate units. The rep_type field distinguishes donor and biol_rep labels. Never link the same number across courses.

~~~bash
python3 -B collections/g28/verify_lineages.py
python3 -B collections/g28/verify_lineages.py --live
~~~

Together the three tables in this directory contain 1,200 distinct CNhs identifiers, experiments, archive runs and FASTQ checksums. They cover 1,190 ontology codes. ENA lists 37,400,616,294 reads, 1,026,262,281,506 bases and 622,628,648,014 compressed bytes. These metadata totals do not measure sequencing quality or participant counts.

## Human cell-line proteome annotations

[Five projects and 400 native acquisitions](LIVER.md) include a reproducible check of missing sample rows and conflicting Cellosaurus identifiers. Preserve the original name and accession separately when linking studies.

## Human promoter and developmental controls

The [run table](promoter-runs.tsv) connects 352 human GEO samples in 13 series to 396 ENA run records. A [verification script](verify_promoter_runs.py) checks the table locally or compares it with the public GEO and ENA records. Filter by `geo` before selecting libraries.

| Series | Human samples | Run records | Runs with FASTQ | Interpretation |
| --- | ---: | ---: | ---: | --- |
| GSE200674 | 18 | 18 | 18 | Two iPSC sources, three stages and three inductions per stage |
| GSE172069 | 84 | 84 | 84 | RNA and chromatin across lineage states and genetic backgrounds |
| GSE225586 | 28 | 68 | 64 | Single-cell, melanoma perturbation and CD44 subsets in one SuperSeries |
| GSE290597 | 3 | 3 | 3 | MEL-st nanopore cDNA and filtered FLAIR models |
| GSE88257 | 2 | 2 | 2 | RAMPAGE from independent growths of the same iPSC source |
| GSE294673 | 27 | 27 | 27 | ReCappable-seq in human tissues and cell lines |
| GSE263449 | 36 | 36 | 36 | CAGE after NIPBL perturbation in nine cancer lines |
| GSE311293 | 26 | 30 | 23 | Targeted ERV methylation and accessibility in DNA |
| GSE233555 | 70 | 70 | 70 | Human ribosome profiling and RNA controls |
| GSE279471 | 18 | 18 | 18 | RNA binding, input and IgG controls |
| GSE206048 | 8 | 8 | 8 | Neural crest marker panel |
| GSE261638 | 8 | 8 | 8 | Neural crest marker panel |
| GSE222639 | 24 | 24 | 24 | Stem-cell to melanocyte marker panel |

### How to join

Use `run` as the file key and `gsm` as the deposited sample key. Keep the condition, assay, biological source and technical splits when estimating independent units. The parent project in `project` can contain subprojects in `run_project` and experiments from other series or species. Use only the matching human GEO entries. In particular, GSE88257 shares BioSample identifiers with 18 additional runs of other assays. Its two RAMPAGE experiments require both the SRA experiment and the BioSample. The GSE206048 SOFT samples lack SRX links. These eight matches use the GSM in the ENA experiment title and a matching BioSample. In GSE290597 the ENA titles omit the GSM, so the SRX and BioSample are essential.

The 385 rows with ENA FASTQ links list a combined 14,180,932,578 spots, 1,860,170,316,413 bases and 1,048,802,742,169 compressed bytes in the 2026-12-28 snapshot. Each row gives the total compressed bytes and matching semicolon-delimited URL and MD5 lists in source order. This is a metadata check. Eleven rows have zero reported reads and no listed ENA FASTQ in this snapshot. They affect four GSE225586 samples and seven runs of GSE311293, including five samples in that series without any listed FASTQ. NCBI Data Locator lists a public SRA archive for all 11 of those runs. For those rows only, the four `ncbi_` columns give the metadata URL, S3 HTTPS link, size and MD5. These are archive records for 85,402,255,211 bytes in total, without independent verification of the full file contents. The SRA archives use a different representation. Keep their checksums and sizes separate from ENA FASTQ. Treat the eleven zero counts as missing metadata until the underlying archives are read.

The three marker panels use targeted assays. Check the primer design before using a panel for a splice or promoter claim. Keep the DNA, RNA-binding, cap, abundance and translation measurements separate. Open access does not resolve downstream use rights.

~~~bash
python3 -B collections/g28/verify_promoter_runs.py
python3 -B collections/g28/verify_promoter_runs.py --live
~~~

The live check reads 26 public GEO and ENA metadata files and the 11 NCBI archive records. It stops on a change in the matching logic, selected fields or totals.

## Start-site and splice-model supplements

[The file manifest](start-files.tsv) gives 55 directly retrievable objects for four studies in [the human run crosswalk](promoter-runs.tsv). Each row identifies the public GEO series, series or sample record, source SOFT file, supplement, exact compressed byte count, SHA-256 digests and retrieval time. All 291,605,114 bytes were retrieved and hashed on 2026-12-28. The hashes identify the fetched versions. They are independent of FASTQ and SRA checksums. The repository contains metadata and a verifier. Check reuse terms before commercial use or redistribution.

| Series | Files | Reference | Contents and counting unit |
| --- | ---: | --- | --- |
| GSE88257 | 15 | GRCh38 | One pooled BED, two individual BEDs, two GFFs, eight strand-specific bigWigs and two sample READMEs. Compare all-read with unique-read signal. The pooled calls reuse the individual libraries. |
| GSE263449 | 9 | hg19 | One filtered table per cell line. Each lists genomic intervals, strand and differential analysis of the unique-read subset. These are neither raw counts nor replicate-level start lists. |
| GSE290597 | 4 | GRCh38 | Three FLAIR GTF files marked denovo.removed and one merged count table. Preserve gene and transcript versions. Verify the model-to-count join and the two splice coordinates before using an isoform. |
| GSE294673 | 27 | GRCh38 | Count tables for 22 human cell-line libraries and five tissues. Human muscle, spleen and kidney occur after interleaved non-human samples. The sum of the Count column is 282,377,369 over the human files. Positions can repeat across annotation rows. |

For ReCappable-seq, retain the strand and the original expansion class. The positions of matching, unclipped records agree with 1-based reference coordinates on the transcribed strand in a 1.28 Mb X/Y check. Verify coordinate conventions locally before combining with BED. Use both X and Y assignments when assessing an identical PAR1 locus. Report flanking coverage separately because a unique-mapping filter can remove both copies. Avoid using a missing filtered call to establish absence.

~~~bash
python3 -B collections/g28/verify_start_files.py
python3 -B collections/g28/verify_start_files.py --live
~~~

The default verifies the manifest, run joins and totals. The live option retrieves four family SOFT files and the 55 selected products, checks file membership, hashes, lengths and basic formats. Use `--cache DIR` instead to check a flat local copy containing the original GEO filenames.

## Matched colorectal RNA

[colorectal-pairs.tsv](colorectal-pairs.tsv) maps 43 paired resections to 86 public runs. Read the pair column as a string. Each pair has one tumor row and one adjacent row. There are 21 early-onset pairs in [GSE196006](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196006) and 22 later-onset pairs in [GSE251845](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251845). The [comparative paper](https://europepmc.org/articles/PMC11047122) identifies which archive contains each cohort. The [earlier study](https://pubmed.ncbi.nlm.nih.gov/36139061/) reappears in that comparison.

GEO titles determine the within-series pairs. The verifier checks the early Normal and Tumor suffixes against the tissue fields. The later C rows all carry a stage and every N row has NA. Each row agrees on experiment and BioSample accessions, GEO identifier and sample title between GEO and ENA. Only series-local pair numbers appear in the table. Compare the bulk tissue arms within pairs and keep cohorts separate. Adjacent tissue is a limited control, and the two series do not establish MSS status for every sample.

Choose one archive per run. The two ENA mates and one NCBI SRA object represent the same library. The 2,647,866,326 spots count pairs once. The checksums and compressed file sizes are archive metadata checked 2026-12-28. Verify the corresponding bytes after transfer. The table includes no participant sequences. Follow the original data terms and verify any commercial use.

Run `python3 -B collections/g28/verify_colorectal_pairs.py` for local checks. Add `--live` to compare every field against GEO SOFT, ENA and NCBI metadata using Python 3.10 or later.

## Public SRA routes for the three FANTOM5 selections

[The SRA table](fantom5-sra.tsv) adds a second download route for the same 1,200 public libraries. Join on **run**. The table preserves the CNhs identifier and submission accession. Library identifiers are distinct here even when times or sample labels repeat.

| Run list | Libraries | Bytes of SRA archives |
|---|---:|---:|
| [Neuron differentiation](fantom5-neuron-runs.tsv) | 48 | 12,504,774,756 |
| [Other differentiation courses](fantom5-lineage-runs.tsv) | 132 | 33,114,859,102 |
| [Tissues, primary cells and cell lines](fantom5-atlas-runs.tsv) | 1,020 | 339,798,742,560 |
| **All three lists** | **1,200** | **385,418,376,418** |

The NCBI public SRA locator returned the archive size, MD5 and public URL for each run on 28 December 2026. The field `sdl` holds that metadata URL. The fields `sra_https`, `sra_bytes` and `sra_md5` describe the full SRA file. The earlier ENA tables describe compressed FASTQ. Use the checksum for the representation downloaded. This index verifies metadata. It does not assert that each archive has been downloaded or that its quality values represent measured error probabilities.

Run `python3 -B collections/g28/verify_fantom5_sra.py` in the repository for a local audit. Add `--live --run DRR009476` to compare a single record with the public locator or `--live` for a paced check of all 1,200. Review changes before replacing recorded file versions. The access and reuse terms in the original three records still apply.

## Splicing, lineage and translation models

[The human run index](splicing-runs.tsv) covers 337 GEO samples in 23 series, with 373 runs and 10,961,971,816 sequencing spots. A paired spot has two reads. Runs, samples, cell backgrounds and patients answer different questions. Do not add these totals to recruitment counts.

- Twenty added series include colorectal RNA and ribosome occupancy, SCLC regulatory studies and controls for alternative starts and splicing. They contribute 354 runs for 318 human samples.
- The other 19 runs extend two existing records. GSE69393 and GSE69394 supply four RNA and seven chromatin libraries from the 11 human profiles in GSE69398. GSE236625 supplies eight RNA libraries in the existing PXD043658 study. Only HT-29 has HLA immunoprecipitation files in that study.
- The 20 human-labeled GSE303043 tumor libraries come from xenografts. Check host sequence before attributing a read to human cancer cells. Excluded from the run index are ten mouse-labeled GSE303043 profiles and four mouse-labeled profiles in GSE69398.
- The three colorectal KRAS series share PMID 38410476. Keep line, time and arm. In GSE278461, join the 73 runs to 37 samples before counting replicates. GSE106858 combines four different assay groups. Use sample titles to identify its 12 footprint libraries and 12 matching RNA libraries. GSE276143 includes reporter and input libraries. Keep them separate from ordinary RNA.
- The Wnt comparison in GSE251665 concerns HCT116. GSE231560 is an ovarian isoform comparator. In GSE342057, an RNA start count at a repeat interval cannot by itself identify a translated frame.

### Files and run counts

GEO sample annotations were matched to SRA experiments and BioSamples. ENA supplied 674 FASTQ links covering 366 runs. Split the HTTPS and MD5 fields on semicolons in matching order. The size is the sum of each run's listed FASTQ files. The `count_source` column identifies ENA or NCBI. The seven remaining runs have NCBI public SRA archive links and checksums totaling 25,038,406,042 bytes. GSE356499 was absent from the ENA results at verification. Its two RKO footprint runs were matched via GEO, NCBI RunInfo and the SRA locator. There is one library per condition.

[The NCBI count table](archive-counts.tsv) gives RunInfo spot and base counts for those seven runs and for 11 previously listed runs in [the promoter table](promoter-runs.tsv). These 18 rows are a join by run accession, with no new samples. In the earlier table the original ENA zero counts for the 11 archives mean missing counts. Use RunInfo instead for those runs. The NCBI table adds 545,441,489 spots in GSE225586 and 8,960,693 in GSE311293. The catalog scales include these counts.

The lookup date is 28 December 2026. Run `python3 -B collections/g28/verify_splicing_runs.py` from the repository root. Add `--live` to repeat the source checks. The URLs and checksums reflect archive metadata, with no claim of complete FASTQ or SRA download. Use the checksum for the selected representation. Check the individual dataset's terms before reusing data.

## Colorectal RNA contrasts and lung comparators

`contrast-runs.tsv` links 164 public human samples in eight GEO series to 164 experiments and runs. Each link agrees on the SRA experiment, BioSample and GEO accession. The table omits sample titles. Use the GEO family record for the original study design. Each paired fragment counts once in the 9,059,563,900 total spots. The 308 FASTQ paths have ENA checksums in matching order and total 1,331,082,222,467 bytes. These are archive metadata.

`contrast-files.tsv` indexes nine GEO supplements. All 272,734,707 bytes were read and hashed on 2026-12-28. The two tar archives have 22 file names that agree with their respective GEO sample lists.

| Series | Runs | Interpretation |
| --- | ---: | --- |
| GSE204749 | 12 | LS174T time course from 0 to 72 hours. The clock and exposure vary together. |
| GSE251666 | 16 | HCT116 RNA decay study. Separate the four groups before comparing with GSE251665. |
| GSE254832 and GSE254833 | 4 each | HCT116 and LS174T KRAS comparisons from a shared study. |
| GSE280217 | 6 | DMS53 RNA. Its parent GSE280219 includes 18 more runs from GSE280218 already in `splicing-runs.tsv`. |
| GSE142186 | 6 | Primary pulmonary carcinoids. The processed file lists candidate fusions. |
| GSE118131 | 30 | Pulmonary carcinoids, separate from the SCLC cohort. |
| GSE60052 | 86 | SCLC tumors and normal lung. The series reports 79 tumors and seven normal tissues. |

Run `python3 collections/g28/verify_contrast_runs.py` for offline checks. Add `--live` to rebuild the GEO and ENA joins or `--supplements` to check the files. The verification does not download the FASTQs. Check the source terms before reuse.

## Sheffield 3-prime UTR splicing files

[Sudbery, Riley, Wilson and Alexandru-Crivac, ORDA v2](https://doi.org/10.15131/shef.data.25612722.v2) report 7,897 TCGA tumor and normal samples. The provider lists CC BY 4.0. This index preserves file IDs and original names, adds folder links and checksums, and contains no patient measurements.

Use `utr-files.tsv` to resolve all 157 file IDs. A join on filename would collapse the release to 56 entries. In particular, the assembly and the subset in the UTR annotation directory share a name. Use ID 55078838 for the larger TCGA assembly and 55078784 for the subset. The 20 cohort folders have different file sets.

| Cohort | Transcript expression | Junction counts from rMATS | Retained intron tests | Splice fraction table |
| --- | ---: | ---: | ---: | ---: |
| Colon | 45691326 | 45688257 | 45688032 | 45688299 |
| Rectal | 45688161 | 45687978 | 45687885 | 45688008 |
| Lung | 45693186 | 45688422 | 45688167 | 45688437 |

Read the [authors’ definitions](https://ndownloader.figshare.com/files/46351828) before combining outputs. The `pso.tsv.gz` definition uses spliced reads in the numerator, while the rMATS tables describe intron retention. Check against the actual counts. The colon expression file has seven fields on the first row. The other 17 expression files have six. Four rMATS test files have 24 fields and 13 have 23, excluding the older file.

Run `python3 collections/g28/verify_utr_files.py` to check the saved table. Add `--live` to compare both API records, or `--prefixes` to also repeat the file checks. The index includes full-file MD5 values supplied by the host. Each independent SHA-256 covers the first 65,536 bytes or the entire file when shorter. The 9,313,842 checked bytes support format and identity checks. Full downloads require their own integrity checks.

### Joining neuronal spectra to V47 search results

[PRIDE PXD069736](https://www.ebi.ac.uk/pride/archive/projects/PXD069736) and [Zenodo 16897791](https://doi.org/10.5281/zenodo.16897791) use different numbers for **all twelve** groups. To recover a spectrum from `V47/orfanage/hybrid_percolator.tsv`, join the numeric suffix of the first PSMId field to `zenodo` in [neuron-fractions.tsv](neuron-fractions.tsv). Use the resulting `pride` number for both `fileN.mzXML` and `fileN.mzid`. Keep the original scan number and charge. For example, V47 group 10 belongs with PRIDE file 2. The table identifies files, not sample channels, replicates, peptide validity or HLA presentation. Verify other releases and search tables separately.

[neuron-files.tsv](neuron-files.tsv) has complete download addresses, byte counts, verification timestamps and SHA-256 values for the 24 PRIDE files (15,122,208,109 bytes). The [PRIDE listing](https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD069736/files?pageSize=100) also lists RAW files. The checks here cover the converted spectra and identification files. For the [V47 archive](https://zenodo.org/api/records/16897791/files/V47.zip/content) use SHA-256 `5c1e504fa93292a5567ffe34ad36fb164cd748e56c4e7078cd65080313308801`. Check the rights for each source.

The parent RAW name comes from mzXML. Across 568,777 second-stage scans (`ms2`), 61,123 deposited V47 calls met the filter. Retain one distinct charge and plain 7–45 residue sequence per group and scan after filtering at reported q ≤ 0.01. Test all 144 pairings. Require scan, charge and precursor mass within 25 ppm allowing isotope offsets 0, 1 or 2, with carbamidomethyl C and the 229.162932 Da tag on K and the N terminus. The winning even-scan pairing for each file is unique. Those twelve choices cover all twelve groups once.

- `even` and `odd` give matches out of the corresponding `_n` totals. Even scans gave 30,627 of 30,628. All 30,495 odd scans agreed independently of the choice. Scan 62340, charge 3 in file 2 missed at 25.029 ppm and remains a failure.
- `charge` counts same-scan charge matches. `pass` adds the mass check. Using the file number as the group (`same_number`) gives just 16 matches. Summing the best wrong group per file (`other_best`) gives 41. `other_even` and `other_odd` maximize over alternatives separately. `minus_one` and `plus_one` move the scan one step within the selected file.
- `comet` counts V47 calls with the same scan, charge and exact sequence among the PRIDE Comet candidates, regardless of rank. Those agreements total 58,339 versus one under equal numbering (`same_comet`). `other_comet` gives the best other group for each file. Both searches use the same spectra.

Run `python3 collections/g28/verify_neuron_fractions.py` for an offline table check. Add `--zip V47.zip --pride DIR --mzid` with the referenced files in place to verify hashes, recompute all 144 comparisons and check the assignments. The verifier uses only the Python 3.10+ standard library.

### Colorectal model RNA and the C2L2 replicate map

[model-runs.tsv](model-runs.tsv) connects 326 RNA runs from 272 GEO samples in ten public series to 544 ENA FASTQ paths. File sizes and MD5 values for FASTQ files come from ENA metadata. Each row's byte count is the sum for its paths. Join the exact experiment and BioSample. A project search alone will also return unrelated records for the ENCODE series. [model-files.tsv](model-files.tsv) lists all 14 GEO supplements, 851,775,158 bytes in total, with a SHA-256 for each complete file. [model-members.tsv](model-members.tsv) resolves all 95 regular files in the five tar archives, including each internal name, sample, size and SHA-256. Check rights at the source.

- **GSE280041** covers 26 cell lines with two replicate labels each. [c2l2.tsv](c2l2.tsv) links each label to its short-read sample, run and TPM file, and to its long-read sample, two runs and two matrix columns. The run pair and column pair are sets. Their order does not identify a run with a particular column.
- **GSE184566, GSE249656 and GSE275702** include COLO320-DM reference, derivative or time-course RNA. Keep the two strand tracks per GSE249656 sample together. The GEO series and library descriptions say total RNA. The inconsistent GRO-seq wording in a processing note deserves scrutiny.
- **GSE216379, GSE216380 and GSE216381** cover the cell culture and two xenograft arms of a beta-catenin study. Retain vehicle, analogue, induction and cDNA groups separately. Check for host reads in xenografts.
- **GSE308712 and GSE348203** provide HKDC1 and WEE1 contrasts. GSE348203 groups exonic reads by gene and supplies a separate intron definition file.
- **GSE219418** links four Caco-2 runs to two ENCODE libraries, each with transcript models, abundances and a readme.

For GSE280041 each of 100,965 processed transcript identifiers occurs in the 263,072-row technical matrix. Across all 5,250,180 processed values the maximum absolute difference from summing the two technical columns was below 8 × 10⁻¹². A subset of transcript rows changes a gene denominator. Check the identifiers in each TPM file independently before treating an absent transcript as zero. Replicate labels are not patients.

Run `python3 collections/g28/verify_model_runs.py` to verify the tables offline. Add `--live` to reconstruct links from GEO and ENA, or `--files DIR` to verify local copies of all 14 supplements, match archive members to samples, rebuild the C2L2 map and repeat the matrix comparison. Python 3.10+ with the standard library suffices. Keep assertions enabled.

### ResolveOME plate wells and processed RNA

[GSE354912](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE354912) describes paired DNA and RNA profiling. The 26 public experiments linked here are RNA. Regional DNA coverage appears in the processed objects.

* [resolveome-runs.tsv](resolveome-runs.tsv) maps 1,367 RNA runs to the original R1 and R2 names in the GEO workbook. Join on both filenames or on the public run accession. Well IDs and cell IDs repeat across batches. The two COLO320 derivatives occupy different halves of one plate.
* [resolveome-experiments.tsv](resolveome-experiments.tsv) records the NCBI XML routes and snapshot digests. [resolveome-files.tsv](resolveome-files.tsv) records direct links, sizes and SHA-256 for all eight processed objects and the workbook.
* [resolveome-columns.tsv](resolveome-columns.tsv) gives the one-based RNA assay column and original barcode for 1,042 retained cells. Among these, 1,002 have a mean DNA coverage value. Left join to the run table on `run`. The other 325 libraries include 128 SKGT2 wells without a workbook RDS label and 197 with a file label but no matching RNA column. Missing rows do not encode zero expression. Treat the noninteger assay as processed.

On 2026-12-28 the [ENA project report](https://www.ebi.ac.uk/ena/browser/view/PRJNA1563310) returned zero reads and no FASTQ paths for 315 runs across all six models. NCBI reported 57,584,225 spots across those runs, including 224 runs with processed RNA. Keep the SRA counts. Use `sra_https` and compare the downloaded body with `sra_bytes` and `sra_md5` for the normalized SRA object. Original FASTQ, ENA FASTQ and SRA checksums refer to different objects. The table reports archive metadata. It makes no claim about local read retrieval. Check the live services for subsequent changes.

Run `python3 collections/g28/verify_resolveome.py` for offline checks. Add `--live` to repeat the metadata join and `--files DIR` to verify the nine GEO downloads. With local files, `--rds` also rebuilds the barcode and column map using Python rdata 1.1.0, pandas and NumPy. The verifier replaces workbook hyphens with periods and allows one terminal period only for batch AAG7YVWM5. Each normalized barcode must match one well in the specified file.

### One shared COLO320DM evidence source across two studies

[The run map](ecdna-runs.tsv) joins 29 runs and 16 BioSamples from [PRJNA1110283](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1110283) and [PRJNA1346268](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1346268) to 39 ENA FASTQ paths. Use NCBI spot and base counts for normalized SRA, and `ena_spots` and `ena_bases` for ENA. The counts differ for SRR35919085. The [source list](ecdna-sources.tsv) records the NCBI XML retrievals. `python3 verify_ecdna_runs.py --live` repeats both metadata joins. The FASTQ and full-archive checksums in this map are provider metadata.

**Keep SRR28996237 and SRR35919084 in the same split.** Their projects, BioSamples, submitted formats, archive checksums and spot order differ. All 1,906,845 read lengths agree after sorting, including 22,743 singleton lengths. Only 67 spots match by position. The [length table](ecdna-lengths.tsv) includes the expected count under a random permutation. Treat the two runs as one WGS evidence source. Distinct values of `length_group` elsewhere make no assertion of independence.

The quality check was specified before comparing the two length profiles. In the first archive, 22,581 reads had unique lengths of at least 10,000. For j from 0 through 31, take zero-based rank floor((2j+1) × 22,581 / 64) in eligible spot order. Pair by unique length in the second archive. All 32 full quality vectors agree directly, covering 4,081,403 positions. No reversed vector or cyclic next-pair control agrees perfectly. The latter match at 141,684 of 3,257,241 positions in the forward orientation. See [block coordinates and digests](ecdna-quality-blocks.tsv) and [pair counts](ecdna-quality-pairs.tsv). This supports shared sequencing observations. It does not establish who generated them or full base-by-base identity. See the [CoRAL paper](https://pubmed.ncbi.nlm.nih.gov/38981681/) and [fusion study](https://pubmed.ncbi.nlm.nih.gov/41506267/) for the biological contexts.

Run the following in this directory on little-endian Linux. The offline check needs Python 3. The optional replay requires a C++17 compiler and the NCBI VDB development package (tested with 3.2.1). Adjust the include root if installed outside /usr. Replay fetches only the two prefixes and the selected quality blocks into temporary sparse files. It checks range hashes and the compressed READ_LEN column MD5 before decoding with VDB. With local archives add `--archives /path/to/directory` containing the two SRR accessions with a .sra suffix.

```sh
python3 verify_ecdna_overlap.py
inc=/usr/include/ncbi-vdb
g++ -std=c++17 -O3 -I"$inc" -I"$inc/cc/gcc_x86_64" -I"$inc/cc/gcc/x86_64" \
    -I"$inc/cc/gcc" -I"$inc/os/unix" genome_identity.cpp -lncbi-vdb -o /tmp/g28-vdb
python3 verify_ecdna_overlap.py --replay /tmp/g28-vdb
```

Hashes refer to the archive representations inspected on 2026-12-28. Reinspect the layout if the archive changes. No raw reads or per-base qualities are included.

## H2170 amplified regions, fusions and perturbations

Use [amplicon-runs.tsv](amplicon-runs.tsv) to select 38 public runs from five series. Twenty are H2170. The 74 FASTQ paths, sizes and MD5 values come from ENA. [amplicon-files.tsv](amplicon-files.tsv) records five fully hashed GEO supplements. [amplicon-members.tsv](amplicon-members.tsv) maps 52 compressed files by GSM with byte sizes, SHA256 values and decompressed line counts. The spelling of model names varies across the HiChIP deposit.

| Series | What to link | Critical constraint |
|---|---|---|
| GSE293274 | Rapid and ligation DNA with the three deposited graph segments | Ligation contributed to assembly. Test joins separately. |
| GSE293273 | RNA and ATAC barcodes from the companion scAmp dataset | Paired measurements on a cell model. ATAC signal depends on accessibility. |
| GSE247056 | NT1, NT2, MYCp1, MYCp2 H2170 RNA | One run per guide. RSEM uses hg19. |
| GSE228246 | 24 HiChIP runs including six H2170 runs and additional lung and colorectal models | hg19 coordinates. The H2170 guide labels overlap only in NT2 and MYCp1. |
| GSE287607 | Two controls, two ACK1 WT and two ACK1 IDR mutant RNA runs | Test the same splice sites in a different study of this model. |

[amplicon-depmap.tsv](amplicon-depmap.tsv) lists seven hashed files from [DepMap 24Q2](https://doi.org/10.25452/figshare.plus.25880521.v1). Match H2170 using ACH-000481. Link profile-level calls only after consulting the assay maps. Counts of rows are data records excluding headers. Respect the release attribution requirements. The other studies have separate terms.

Run the Python 3.11+ checks in this directory. Omit options for offline consistency checks. Pass original filenames to verify local downloads.

```sh
python3 verify_amplicon_runs.py --live --files /path/to/geo
python3 verify_amplicon_profiles.py --live --files /path/to/24q2
python3 verify_amplicon_joins.py
```

### Replaying two local graph comparisons

[amplicon-archives.tsv](amplicon-archives.tsv) identifies the normalized SRA objects separately from the concatenated READ fields. [amplicon-joins.tsv](amplicon-joins.tsv) compares inward-anchored read intervals with direct concatenation at two 0M links and with two alternate templates. Use the supplied C++17 programs for full replay. On Debian x86-64 with the NCBI VDB development files, zlib and Python edlib 1.3.9, put the original compressed GFA and both normalized archives named SRR32906804.sra and SRR32906805.sra in one directory.

```sh
inc=/usr/include/ncbi-vdb
g++ -O3 -std=c++17 -I"$inc" -I"$inc/cc/gcc/x86_64" -I"$inc/cc/gcc" -I"$inc/os/unix" amplicon_capture.cpp -lncbi-vdb -o capture
g++ -O3 -std=c++17 amplicon_ends.cpp -lz -o ends
python3 verify_amplicon_joins.py --folder /path/to/inputs --capture ./capture --ends ./ends
```

The checker fetches a 208-base [hg38 interval](https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr8;start=127639025;end=127639233) or reads its cached JSON with `--gap`. The 1R to 3L test inserts its reverse complement. The 3R to 1L test skips the first 47 bases of edge 1. Relative to direct concatenation these templates lowered edit distance for 147 of 147 and 145 of 145 even rapid spots and 396 of 398 and 451 of 452 ligation spots. Odd rapid spots informed the diagnostic. The even split tests internal consistency after the initial screen. It is not independent replication. Both fits are conditional on finding the inward anchors. Other nearby templates could fit. Preserve the unmodified graph and avoid inferring a unique breakpoint, complete circle, splice product or peptide from these comparisons.

## ProCan raw spectra and model labels

The public [ProCan-DepMapSanger study](https://doi.org/10.1016/j.ccell.2022.06.010) pairs Sciex WIFF files with WIFF.scan data. For a model such as NCI-H2170 filter [procan-pairs.tsv](procan-pairs.tsv) by `SIDM00716`. Keep the eight different acquisition pairs separate. Use [procan-archives.tsv](procan-archives.tsv) to recover the ZIP URL. This avoids downloading 168,542,846,210 bytes in eight archives when the corresponding members occupy 4,525,182,118 compressed bytes.

The [source hashes](procan-sources.tsv) cover three PRIDE API pages, the community [SDRF](https://ftp.pride.ebi.ac.uk/pride/data/archive/2022/07/PXD030304/PXD030304_community_annotated.sdrf.tsv) and the [run map](https://ndownloader.figshare.com/files/34411136) from [Gonçalves et al., Figshare](https://doi.org/10.6084/m9.figshare.19345397.v1). Credit the study and the run map under its DOI terms, including CC BY 4.0. The PRIDE project has its own license. The table retains the original instrument and batch fields and adds comparison flags and ZIP offsets. All 283 central directories were parsed. Their tail digests cover the ranged bytes only. PRIDE supplies the full-archive SHA1 values. The directory checks do not establish that every spectrum can be read.

| Selection | Number | Interpretation |
|---|---:|---|
| Archive pairs | 6,981 | Each WIFF has a matching path with `.scan` appended |
| Author map | 6,864 | Case-insensitive match preserving spaces |
| Model-linked | 5,800 | 949 SIDM identifiers |
| HEK293T controls | 1,064 | Keep separate from cancer models |
| Outside author map | 117 | Unassigned even when filenames suggest a possible source |
| Joint labels | 5,798 | All cell-line strings agree. Of these, 96 require removal of embedded spaces for the SDRF join |
| Model runs absent from SDRF | 2 | One TC-71 and one ABC-1 acquisition |
| Instrument conflicts | 3,253 | The author instrument is in the WIFF name for all 5,800 model runs |
| Batch conflicts | 275 | Retain both labels for sensitivity checks |

Spaces and case in `wiff` are significant inside ZIPs. The join removes ASCII spaces from the author key only after checking uniqueness. A blank comparison means there is no second source. Cell-line agreement alone does not validate a technical covariate. Six of the eight H2170 instrument fields differ between the maps. The ZIP offsets locate local headers in bytes, starting at zero. The compressed windows start after the local filename and extra fields.

```sh
python3 verify_procan_pairs.py
python3 verify_procan_pairs.py --live
python3 verify_procan_pairs.py --zip 190629.zip
python3 verify_procan_pairs.py --check-pair '190629_8851_00552_00EAE_M01_S_1.wiff'
```

Use `--zip all` for all ZIP directory tails. The last example retrieves about 433 MB, checks decompressed lengths and CRC32 and prints the SHA256 for each member without saving spectra. The original filenames and model assignments refer to a single study. Agreement across metadata representations does not create an independent sample or a peptide identification.

## CCLE proteomes by acquisition and reporter channel

Use the [Gygi sample key and peptide table](https://gygi.hms.harvard.edu/publications/ccle.html) with the [PXD044389 reanalysis](https://www.ebi.ac.uk/pride/archive/projects/PXD044389). The [original paper](https://doi.org/10.1016/j.cell.2019.12.023) describes the common reference signal. Pooled MS2 sequence assignments require separate analysis of the MS3 reporters before attributing a peptide to a cell line. These are whole-proteome experiments. They do not assay HLA presentation.

| Join | Check |
|---|---|
| [ccle-channels.tsv](ccle-channels.tsv) | Match the Table S1 CCLE code, TenPx label and channel to the normalized CSV column and reporter signal. Field and row numbers start at one. The 378 rows represent 375 codes. CAL120, HCT15 and SW948 each have two rows. Exclude the ten bridge components under plex 0 from the model count. Channel 131 is the common bridge. |
| [ccle-raw.tsv](ccle-raw.tsv) | Use the full acquisition basename. All 504 names in the author peptide table match RAW filenames after changing the extension. There are 4,836,292 peptide-table rows and 48 additional runs marked R2 or R3 for plexes 01 and 02. Blank author counts mean absent from this table. |
| [ccle-processed.tsv](ccle-processed.tsv) | One merged mzML and one reanalysis mzTab.gz per plex. The PRIDE files.tsv list drops the .gz suffix on all 42 mzTab objects. The API, directory and checksum file use .gz. Do not assume merged spectrum numbers are the original scan IDs. |
| [ccle-sources.tsv](ccle-sources.tsv) | Input metadata and SHA256 fingerprints, including the complete author peptide and protein tables. The 14 API pages and directory have 1,400 objects. The file-level indexes select 636 objects with archive-supplied SHA1 values. |

**Fraction labels can collide.** In TenPx08, f05422_Prot_08_F04.raw and f05423_Prot_08_F04.raw have different SHA1 values. Their corresponding author entries have 12,714 and 12,329 rows. Neither source labels a fraction 07. Preserve both filenames. A join by fraction would combine them or double count rows.

For H2170 select `NCIH2170_LUNG`, TenPx12, 128c. COLO320_LARGE_INTESTINE is TenPx14, 127n. Avoid inferring the COLO320 derivative from that code. The RAW access route above is PRIDE. Transfer conditions for MassIVE and usage terms on author tables are separate. The database entries describe related analyses of the same acquisitions.

```sh
python3 verify_ccle_runs.py
python3 verify_ccle_runs.py --live
python3 verify_ccle_runs.py --workbook Table_S1_Sample_Information.xlsx --files /path/to/downloads
```

The offline check uses Python 3.11+ and the standard library. The optional workbook check needs openpyxl. The local file check processes whatever listed filenames are present and reports how many. It requires at least one file. Remote sizes and SHA1 from a public manifest are metadata checks. Local hashing is separate.

### H2170 RNA in four additional studies

[RNA runs](lung-model-runs.tsv) connects 122 GEO samples to BioSamples, experiments and ENA files. Exactly 34 sample titles refer to H2170. Keep the model and treatment labels when comparing them. The 122 rows do not represent 122 people. [Processed files](lung-model-files.tsv) lists all seven downloads and [archive members](lung-model-members.tsv) links the 95 individual tables in the two tar files by GSM. FASTQ sizes and MD5 values come from ENA. We verified the GEO downloads independently.

| Study | H2170 RNA runs | Other RNA runs | Interpretation |
|---|---:|---:|---|
| GSE283955 | 6 | 6 | H2170 and H1703 each have two parental and four clone libraries. Preserve the original Cl10 spelling CERB3L1. Use sample characteristics to identify CREB3L1. The runs are shallow. |
| GSE292426 | 6 | 19 | Xenografts. The normalized H2170 file repeats the vehicle 1 header over different values. Keep the columns separate and use GSM identifiers for replicate comparisons. |
| GSE181673 | 20 | 63 | H2170-YVMA is engineered. CTG-2543 in the design conflicts with CTG-2534 in sample titles and filenames. Keep that identity unresolved. |
| GSE128956 | 2 | 0 | MET overexpression in both libraries. The FPKM worksheet uses an older genome annotation and one sample per construct. |

The GSE181673 BioProject includes [six genomic amplicon runs](lung-model-excluded.tsv) that are absent from its RNA sample list. Do not include them in the RNA total. Use `python3 -B collections/g28/verify_lung_model_runs.py` to check the tables locally. Add `--live` to rejoin the GEO families and ENA reports or `--files DIRECTORY` to check all seven downloads, the archive membership and the compressed table hashes. No raw sequencing data are distributed here. Check original commercial and reuse terms.

### GSE283955 archive depth

The [library audit](lung-model-depth.tsv) matches each of the 12 deposited Salmon tables to a paired SRA run. The sum of NumReads ranges from 89.36 to 103.25 times the number of archived spots in the corresponding run. This remains a large discrepancy if both reads in each pair are counted. The sample protocols describe an average of 35 million reads per library after filtering. The 12 public runs contain 4,797,152 spots in total. Their original archive MD5 values, locally measured SHA256 values, read counts and base counts agree with the run metadata.

The archive alone cannot reproduce the deposited expression estimates at their reported depth. The reason for the difference is unresolved. Avoid pooling Salmon counts with counts obtained by directly searching these archived reads. A zero in the latter has limited sensitivity. When comparing splice fractions or per-million values, use the measured run depth and consider selection of the archived subset.

Run `python3 -B collections/g28/verify_lung_depth.py` to check the table and joins. Supply `--files DIR` for the GEO tarball to recompute the sums with decimal arithmetic, `--archives DIR` for the twelve original RUN.sra files to check both hashes, or `--live` to recheck current NCBI file sizes and MD5s. A regenerated archive may change its digest. Preserve the version used in downstream work.

### Melanoma RNA, ribosome footprints and comparator libraries

[translation-runs.tsv](translation-runs.tsv) links 123 GEO samples from ten studies to 144 SRA runs and 164 ENA FASTQ files. The join requires matching SRX and BioSample. ENA checksums describe the deposited files. The map itself uses no sequencing payload. In GSE125832 all eight records say paired but each points to a single file. GSE317536 also has one such record. Check the read structure in these nine runs before specifying paired processing. Use the assay column to distinguish RNA from footprints. In GSE279472 the 45 runs map to 24 samples.

* In GSE206464, 18 of 20 short-read case labels also have long-read runs. The former have gene FPKM summaries and the latter have separate count files. Treat the IDs in the long-read files as sample-specific until their transcript structures are verified.
* In GSE317536, [translation-columns.tsv](translation-columns.tsv) reconciles the 23 processed matrix columns with GEO sample labels and condition. Ten labels have both primary and metastatic tissue. Read the matrix total and the ENA spot count separately. The within_study key restarts in each series. It cannot establish independence or a match across studies.
* For GSE210998 the six runs belong to three models. The archive instead has two types of summary under the first replicate accession for each model. Use the [archive members](translation-members.tsv) and [supplement checksums](translation-files.tsv) to separate these units. The 13 checked files cover nine studies. For GSE279472 the map covers the raw run metadata only.

Run `python3 verify_translation.py` to check the snapshot. Add `--live` to rebuild the joins from GEO and ENA or `--files DIR` to verify downloaded supplements and the matrix mapping. All checks use public study metadata and file structure. Footprint counts alone cannot establish translation of a specific isoform or HLA presentation.

### Matching raw CCLE alignments to the actual profiles

[Alignment records](ccle-alignments.tsv) retain the assembly, model condition, sample ID, profile ID, file size and publicly listed index for 2,547 alignment files in the [AWS inventory](https://depmap-omics-ccle.s3.amazonaws.com/metadata/inventory.csv). [Model rows](ccle-assays.tsv) connect 1,131 models to their RNA, whole-genome and exome profiles. Use the model ID for the line, the condition ID for the recorded culture condition and the profile ID for the actual assay.

The last two fields of each model row have four flags. In order, a value of 1 means the two condition IDs agree, the two reference build labels agree, both indexes are listed, and both profiles match the corresponding model defaults in [DepMap 24Q2](https://doi.org/10.25452/figshare.plus.25880521.v1). NA means at least one assay is missing.

| Assays | Both present | Same condition | Same build | Both indexes listed | Both defaults | All four |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| RNA and WGS | 932 | 920 | 105 | 172 | 355 | 5 |
| RNA and WES | 483 | 480 | 42 | 82 | 395 | 32 |

Each of the four checks answers a separate question. A missing index can require streaming and a different assembly can require coordinate conversion. A different default calls for checking which DNA profile produced a published genotype or copy-number table. Many models have both WES and WGS. Different defaults do not invalidate an assay. RNA and DNA from the same model are related measurements. Model counts do not establish independent donors, authenticity or cancer subtype. Preserve the identity warning for ACH-000467 in the DNA record.

H2170 (ACH-000481) illustrates the distinction. PR-oxG0N4 RNA uses hg19 with no index listed. PR-R8t2N2 WGS has an hg38 index and is the 24Q2 DNA default. PR-k2Nrz8 WES has an hg38 index and is a different profile. All three use the same condition ID. The exact CCLE name joins to TenPx12 channel 128c in [the TMT map](ccle-channels.tsv). There are exact TMT labels for 372 models. This name join requires a unique nonempty CCLEName in Model.csv. Retain repeated channels as related observations. A channel label does not establish protein detection.

Run `python3 -B collections/g28/verify_aws_pairs.py` from the repository root. Add `--live` to recheck the metadata against the 28 December 2026 AWS inventory snapshot and two 24Q2 source tables by SHA256. A changed upstream file prompts a review. The verifier downloads metadata only. Missing index values describe this snapshot. Alignment availability, reference checksums, usage rights and individual read quality require separate checks.

### DNA contacts, multiome pairs and clonal copy number

Start with [ecmodel-runs.tsv](ecmodel-runs.tsv) for 25 paired runs. [The FASTQ map](ecmodel-fastq.tsv) lists both mates, ENA-reported compressed bytes and MD5. Check the digest after downloading. [The six metadata sources](ecmodel-sources.tsv) were read on 28 December 2026. Keep each study separate and join mates by run. The source labels do not establish independent donors, cells or even independent libraries across studies.

| Study | Join | Interpretation |
| --- | --- | --- |
| PRJNA1259562 | Match each Hi-C run to the SRA experiment. | GBM39 and GBM39HSR have three runs each. H2170 has one. Contacts can cross molecules. |
| PRJNA1472115 | Group the RNA and ATAC runs by BioSample. | For every ATAC run SRA reports an extra 24 bases per spot. Inspect that read and the barcode design before combining the two assays. H2170 lengths differ from the other three models. |
| E-MTAB-16119 / PRJEB113036 | Match the SDRF ENA run and experiment, then retain **both** derived file columns. | Two rows per run describe the FASTQ mates. Twelve processed CSVs map to ten runs. ENA counts 76 bases per pair. Empty SRA fields mean the crosswalk uses the ENA and SDRF sources. |

[ecmodel-processed.tsv](ecmodel-processed.tsv) lists the 12 copy tables and two metadata files with verified SHA256 values. Keep barcodes local to their source file. The H2170 clonal table has 5,090 rows, 5,078 different BC strings and 21 clone labels. A COLO320DM row lacks copy measurements. The Fig1_CellLines table includes five cell labels despite the single SDRF run relation. The two files linked to the COLO320HSR parent run use different cell labels. Preserve these discrepancies when aggregating.

[ecmodel-publications.tsv](ecmodel-publications.tsv) lists 27 verified XLSX and ZIP supplements from four papers. [ecmodel-members.tsv](ecmodel-members.tsv) records non-directory content outside the macOS metadata tree. [ecmodel-worksheets.tsv](ecmodel-worksheets.tsv) counts serialized worksheet rows, including header and formatting rows. The checksums refer to source files. An S3 multipart ETag differs from a whole-file MD5. Consult publisher and repository terms before reuse.

- In [ec3D](https://doi.org/10.1038/s41467-025-67614-7), Supplementary Data 4 and 5 describe ordered segments and duplicated regions. Preserve copies when comparing genomic intervals.
- In [scAmp](https://doi.org/10.1038/s41467-026-76417-3), the source ZIP includes a large TSV and a workbook. Check expanded sizes before reading them.
- [Shibata et al.](https://doi.org/10.1038/s41467-026-76566-5) describe cellular and clonal heterogeneity in copy-number distributions. The paper supplements and the processed deposit have separate inventories.
- The [Cell study](https://doi.org/10.1016/j.cell.2025.12.009) associated with PRJNA1346268 includes a broader fusion panel in Table S1. It contains three H2170 WIPF2–CCDC26 breakpoints. A match in the paper may reuse a discovery sample. Gene copy and junction-local copy can have different definitions.

Run `python3 verify_ecmodel.py` from this folder for offline consistency checks. Add `--files DIR` to recompute SHA256 for any processed files or publication supplements present under their original names. The checks do not require downloading the raw sequencing files.

### Model coverage across seven DepMap 24Q2 matrices

The [matrix inventory](release-matrices.tsv) and [model crosswalk](release-models.tsv) accompany the [Broad DepMap 24Q2 Public release, version 1](https://doi.org/10.25452/figshare.plus.25880521.v1) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The crosswalk combines release identifiers, assay availability and counts of filtered fusion rows. The tables report measurements of coverage and file provenance. They omit individual gene scores.

| OncoTree label | Registered models | CRISPR row | At least one filtered fusion | All seven matrices |
| --- | ---: | ---: | ---: | ---: |
| SCLC | 81 | 26 | 56 | 21 |
| COAD | 71 | 47 | 63 | 37 |
| READ | 13 | 11 | 12 | 10 |
| All labels | 1,959 | 1,150 | 1,514 | 859 |

- The `model_id` column joins to ModelID. The first field in each matrix holds a model ID, even if the column header is empty. Gene identifiers in parentheses distinguish names that may have aliases. Each binary column from `effect` onward indicates row membership. A zero indicates no row. A one can still include missing genes or missing values.
- The CRISPR matrices have matching model sets and identical headers. The released effect, uncorrected effect and probability are related measures. A gene-level screen cannot identify which splice product accounts for an effect. Reading uncorrected depletion alone is especially risky in amplified regions.
- The default profile keys join to the two profile-level segment tables and to unfiltered RNA fusion calls. See [the earlier source file map](amplicon-depmap.tsv). There are 1,065 models with a CRISPR row, a relative gene copy row and a filtered fusion. Among the 859 covered by all seven matrices, 858 have a listed filtered fusion.
- The released relative gene values and portal log2(value + 1) values are separate from absolute copy number. Estimate local dosage from the segment containing the breakpoint in the appropriate matched DNA profile. Avoid transferring copy values between releases or assuming a gene is fully inside one segment.
- Model counts include related lines. OncoTree labels alone cannot establish microsatellite status. The 100 registry models absent from all seven matrices remain in the crosswalk.

All seven original matrices were streamed in full and checked against the provider MD5 values. The inventory includes SHA256, column counts and original file endpoints. Run `python3 verify_release.py` offline to check the crosswalk. Add `--files DIR` to check local copies by original name, including every row and the model set.
