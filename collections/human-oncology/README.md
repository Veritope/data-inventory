# Human oncology evidence review

**28 December 2026** · [Reviewed records](datasets.tsv) · [Claude Conjectures](conjecture-sources.tsv) · [Study overlaps](study-links.tsv) · [Data dictionary](TABLES.md)

This review covers small cell lung cancer (SCLC), microsatellite-stable colorectal cancer (MSS CRC), and the human tissue, model and clinical controls needed to interpret the evidence. The 605 reviewed records include 604 additions and one update to an existing series, [GSE108989](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE108989). They include companion releases and references. The number of independent cohorts is smaller. Current access, provenance and caveats live in the [catalog index](../../index.json).

Start with the question that changes how a dataset should be used.

| Question | Evidence to open first | What to check |
|---|---|---|
| Can an SCLC expression contrast separate treatment from sample handling? | [TumorMiner archive](https://doi.org/10.5281/zenodo.18343141) and [clinical supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13571741/) | The 235 specimen labels map to 212 patient labels. None of the four sources contains both known treated and known untreated specimens. Use a separate cohort for a treatment contrast. |
| Can one SCLC model reproduce a clinical observation? | [Longitudinal evolution tables](https://pmc.ncbi.nlm.nih.gov/articles/PMC10972747/), [chromatin and xenograft tables](https://pmc.ncbi.nlm.nih.gov/articles/PMC13710148/), [replication analyses](https://pmc.ncbi.nlm.nih.gov/articles/PMC13566540/) | Track original tumor, treatment history, specimen site and model lineage. Keep a patient's related specimens in one evaluation split. |
| Which pretreatment rectal samples have an interpretable response endpoint? | [MSK clinical records](https://www.cbioportal.org/study/summary?id=rectal_msk_2022), [RNA subset](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE209746), [FFPE panel](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE303720) | MSK has 801 sample records and 738 patient keys. Of 310 binary response records, 302 have the two-year inclusion flag and 279 of those have an explicit MSS label in the default sample list. Require a specimen link before adding RNA. |
| Can colorectal RNA and protein evidence be paired? | [GSE312236](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE312236), [PXD071022](https://www.ebi.ac.uk/pride/archive/projects/PXD071022), [workbooks](https://pmc.ncbi.nlm.nih.gov/articles/PMC13254395/) | All 26 labels link to two raw proteomics files per specimen. Twenty labels say MSS and six say MSI-H. Two MSS entries mention muscle or a stromal tumor and need site or histology review. |
| Can spatial markers be linked to recurrence? | [Stage III imaging mass cytometry](https://doi.org/10.5281/zenodo.13901180) and [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC11973205/) | All 52 cancer labels matched. The 520 cell-type fractions agreed within 10⁻¹². Of 33 records with a negative MSI_any flag, 31 have a recurrence label. Ten additional records lack MSI_any. Check assay details, censoring and follow-up before estimating risk. |
| Can a tissue annotation stand in for cell state? | [HTAN portal study](https://www.cbioportal.org/study/summary?id=crc_hta8_htan_2024) and `moorman-2024-mss-crc-metastasis-plasticity` | The H5AD keys match 80 of 83 portal specimens. Of 21,026 non-tumor cells, 2,909 come from primary tumor specimens. Keep specimen and cell labels separate. |
| Are discontinuation and endpoint data interpretable? | [Registry coverage](registry-coverage.tsv), [reviewed trials](trial-review.tsv), [ctDNA residual disease supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13863462/) | Preserve stopping reason, analysis population and the denominator for each outcome. Registry enrollment can include several unrelated subgroups. |

## Where the source data change the interpretation

* **SCLC RNA column order.** In [GSE60052](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60052), only five of 86 measurement columns have the same sample in the corresponding position of the GEO series matrix. A positional join mislabels seven tumors and all seven normal specimens. The [column map](jiang-columns.tsv) resolves every column by title after trimming whitespace and removing the terminal `.normal` marker. [Jiang et al.](https://doi.org/10.1371/journal.pgen.1005895) describe a differential expression analysis of 48 tumors and six adjacent normal samples. The deposited matrix covers 79 tumors and seven normal specimens. Do not infer the published comparison subset or donor pairing from those counts.
* **Specimen preparation in SCLC.** In the TumorMiner annotation, all 150 specimens with no prior treatment recorded as `None` are frozen. Among 81 with prior treatment, 73 are FFPE and eight are frozen. Four have unknown treatment history. Source and treatment are confounded even before preservation is considered.
* **Original atlas studies.** [GSE81861](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE81861) lists 590 primary tissue and 630 cell-line records. [GSE206301](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE206301) uses a common colon biopsy field even for 23 entries marked PBMC. Read each attribute by its name because the position of the patient ID varies across the sample columns.
* **Early colorectal disease.** [GSE337193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE337193) describes 24 patients and 26 tumors. Its archive contains 17 specimens, 14 labeled pMMR and three dMMR. The 17 CSV headers use two layouts with 12 differences involving CD20 and CD206-MRC1. Match fields by name after resolving the panel definitions.
* **Matrix labels.** [GSE283029](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283029) calls a UTF-16 table `raw_counts`, but 126,369 of 162,104 measurements are fractional. [GSE329984](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE329984) describes four cell lines. The deposited sample table labels 54 SW620 and 54 U138 records. Use [the file checks](geo-table-checks.tsv) to recover the column ranges and decoders.
* **Survival metadata.** [GSE24551](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE24551) has 333 assay records across gene and exon measurements. Its event field contains time-like values and its years field is binary. Resolve the source definitions before fitting a survival model. The series shares 83 sample accessions with GSE30378.
* **Clinical reporting.** [NCT04625803](https://clinicaltrials.gov/study/NCT04625803) enrolls 64 participants. The MSS/pMMR primary outcome reports seven of eight analyzed participants. [NCT04068103](https://clinicaltrials.gov/study/NCT04068103) has a posted phase III recurrence endpoint with zero analyzed participants in both groups and no measurement. A missing value cannot be scored as a zero event rate.
* **Discontinuation.** The sponsors of [NCT05167409](https://clinicaltrials.gov/study/NCT05167409), [NCT06784947](https://clinicaltrials.gov/study/NCT06784947) and [NCT03791398](https://clinicaltrials.gov/study/NCT03791398) respectively cite safety concerns, drug availability and lack of efficacy. Keep these different reasons visible.
* **Genetic associations.** The [2021](https://doi.org/10.1002/ijc.33739) and [2022](https://doi.org/10.1002/ijc.34046) COIN publications share trial populations. Their 60 original summary files provide chromosome, position and p-value. They cannot establish effect magnitude or direction on their own. The first publication describes 40 genome-wide analyses and the catalog distributes 41 files.

## Which recent articles share data or have corrections?

The [seven searches](literature-searches.tsv) cover 2023 through 28 December 2026. They include SCLC recurrence and spatial profiling, MSS or pMMR colorectal disease, organoid concordance, model identity and translation. They returned 1,034 hits and [1,013 distinct provider records](literature-screen.tsv). Records include protocols, preprints, notices and incidental matches.

* **Versions.** [Europe PMC](https://europepmc.org/) links 49 of the 156 preprints to articles. Crossref supplied 35 links and title and first-author matching supplied 14 candidates. For 41 links both records passed the searches. Inspect the [version links](literature-relationships.tsv) before counting independent reports.
* **Corrections.** Thirteen articles have 14 PubMed correction links. [PMID 37416284](https://pubmed.ncbi.nlm.nih.gov/37416284/) is the retraction notice for [PMID 35586668](https://pubmed.ncbi.nlm.nih.gov/35586668/). The underlying article falls outside this search. Preserve the direction of the notice.
* **Data reuse.** [Archive mentions](literature-archives.tsv) connect 13 records to GSE39582 and 11 to GSE60052. A mention can refer to a comparator. [PMID 42192968](https://pubmed.ncbi.nlm.nih.gov/42192968/) cites [GSE279570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279570), a COPD series. Check the tissue and population at the archive.
* **Trial links.** Of 257 [paper–registration pairs](literature-registrations.tsv), 68 have evidence on both sides and only 13 carry the registry's explicit RESULT role. An NCT number can refer to a prior trial, a citation or enrollment criteria. Check the actual outcome and analysis population.

## What do the newly linked archives add?

The follow-up contributed 25 GEO series, five additional ENA projects and two CC0 PRIDE projects to the review. The [manifests](ena-manifests.tsv) also cover 12 projects linked to new GEO series. Adding archive records can improve provenance without adding independent patients.

| Source | Deposited unit | Consequence for analysis |
|---|---|---|
| [Limited-stage SCLC](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1014231) | 79 regions from 25 patients | Keep regions from the same tumor together. The [publication supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC11336901/) describe this study. |
| [Human liver biopsy](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150766) | One human SCLC biopsy | A single specimen can describe variation among its cells. Patient-level replication needs separate tissue. |
| [Colorectal trial](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254054) | 480 runs for 120 regions, 60 tumor and 60 stroma | Recover patient and region keys before joining outcomes to [NCT03539822](https://clinicaltrials.gov/study/NCT03539822). |
| [Rectal biopsies](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242786) | 15 profiles from seven patients | The field named `genotype` holds five complete and ten incomplete response labels. It cannot establish molecular subtype. |
| [Paired colon RNA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146009) | 65 records with 32 matched tumor and adjacent tissue labels, plus one tumor | The study design describes 80 samples. Verify the matrix columns before using all public pairs. |
| [Stage and recurrence](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE106584) | 156 profiles, including 11 stage I and 14 stage IV | The title emphasizes stages II and III. Only 131 profile labels fall within those stages. |

## Which assay labels survive comparison with the original files?

These [nine GEO checks](geo-join-checks.tsv) compare the [supplementary tables](geo-join-matrices.tsv) with series records and, where available, individual files. In four comparisons [19,405,915 values agree](geo-join-comparisons.tsv) after matching the relevant keys. Repeated values provide a consistency check. Count each biological sample once.

* **GSE131907** is a [lung adenocarcinoma comparator](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907) cited by [PMID 41781968](https://pubmed.ncbi.nlm.nih.gov/41781968/). All 208,506 raw UMI column names match the annotation index. Only one is in the same position. A positional join assigns the wrong sample to 204,654 cells and the wrong tissue origin to 174,396. Use the supplied `Index` combining barcode and sample. A barcode alone is ambiguous for 50,879 rows. All 58 sample totals agree with the workbook, which contains 44 patient labels.
* **GSE146009** has [two larger files labeled RawCounts](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE146009). The isolate keys recover 32 tumor and adjacent tissue pairs plus one tumor. Only one of 65 columns is in the corresponding position after the GEO metadata is restricted to each file. The files contain 692,307 fractional values. Confirm the scale before choosing a count model. The two smaller tables cover 23 complete pairs plus one tumor. All 1,273,793 shared values agree after matching the original feature names and isolates. Feature sets differ.
* **GSE261004** has [39 sample files](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261004) and a combined sheet with 38 measurement columns. Matching the file stems and 21,637 retained gene names reproduces all 822,206 values. Resolve why the additional record was omitted before including it.
* **GSE103479** has [156 arrays](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103479) and 110,961 probe labels. Only 1,642 probes occupy the same row in the annotation table and GEO matrix. All 17,309,916 measurements agree after joining by probe. [GSE55830](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE55830) and [GSE59857](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59857) each supply a detection p-value alongside every signal. Keep the two scales separate.

Two tables, the SB normalized file of GSE146009 and the [H2081 count file](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245123), each repeat the labels `1-Mar` and `2-Mar`. Retain source row numbers until the original identifiers are available. The [organoid table](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE251958) has 45 empty values. It and the H2081 table have no exact column matches to the GEO titles or accessions. In [GSE242786](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242786) all 15 two-digit suffixes agree in order with the sample descriptions, but the full names differ. Treat the mapping as provisional.

## Which registered populations can support a comparison?

The two ClinicalTrials.gov screens found [8,417 interventional](registry-coverage.tsv) and [2,301 observational](observational-studies.tsv) study records. The criteria use wording in titles and condition fields. Check the actual population before using a study.

* **Histology.** Both observational records with an SCLC mention and results also list other conditions. [NCT00883181](https://clinicaltrials.gov/study/NCT00883181) includes several solid tumors. The title of [NCT01540045](https://clinicaltrials.gov/study/NCT01540045) specifies non-small cell lung cancer. A condition match alone cannot supply SCLC-specific outcomes.
* **Study size.** [NCT04369053](https://clinicaltrials.gov/study/NCT04369053) reports 48,995 enrolled and a denominator of 27,010 for each of four primary outcomes. Neither number counts cancers. [NCT03039595](https://clinicaltrials.gov/study/NCT03039595) reports 150 enrolled but different denominators for the ploidy and stroma outcomes, 140 and 143 respectively.
* **Measurement availability.** Across 1,210 studies with results, 751 outcomes in 216 studies are marked posted with no measurement rows. All 1,542 denominator entries for these outcomes are zero. The [outcome checks](outcome-checks.tsv) also flag 96 outcomes with a denominator unit other than participants, including lesions, sites and participant-weeks.
* **Sample retention.** Of 712 observational studies reporting retained samples, 61 report plans to share individual data. Only four provide both criteria and a URL. A data-sharing plan gives no assurance of specimen access.

The [eight denominator examples](observational-denominators.tsv) link to reviewed registry records. To see why a sharing link needs a separate check, follow [NCT06656936](https://clinicaltrials.gov/study/NCT06656936). Its repository lists [two survey instruments](registry-instruments.tsv), one for patients and one for pharmacists. The published versions predate trial enrollment. The files do not establish access to trial participants’ records.

## Is a registry citation usable as a result?

[ClinicalTrials.gov](https://clinicaltrials.gov/) lists 16,500 references across 3,670 of the screened studies. The [publication index](registry-publications.tsv) resolves all 13,000 distinct PMIDs. Another 636 references lack a PMID. A citation can supply background, reuse data from another report or describe the same analysis in another format. The same PMID occurs in multiple studies for 1,591 papers.

**Check the publication record before using a number.** The [notice table](registry-notices.tsv) preserves 485 erratum links for 457 papers. Assess what an erratum changes before pooling outcomes. Two papers have been retracted and three carry expressions of concern.

| Registry record | Source type in the registry | Article and notice |
|---|---|---|
| [NCT04331535](https://clinicaltrials.gov/study/NCT04331535) | BACKGROUND | [29669162](https://pubmed.ncbi.nlm.nih.gov/29669162/) · [Retraction](https://pubmed.ncbi.nlm.nih.gov/30875106/) |
| [NCT05396300](https://clinicaltrials.gov/study/NCT05396300) | DERIVED | [39734708](https://pubmed.ncbi.nlm.nih.gov/39734708/) · [Retraction](https://pubmed.ncbi.nlm.nih.gov/40656604/) |
| [NCT07050485](https://clinicaltrials.gov/study/NCT07050485) | RESULT | [18279948](https://pubmed.ncbi.nlm.nih.gov/18279948/) · [Expression of concern](https://pubmed.ncbi.nlm.nih.gov/20226971/) |
| [NCT03309722](https://clinicaltrials.gov/study/NCT03309722) | BACKGROUND | [23950211](https://pubmed.ncbi.nlm.nih.gov/23950211/) · [Expression of concern](https://pubmed.ncbi.nlm.nih.gov/35425964/) |
| [NCT05558436](https://clinicaltrials.gov/study/NCT05558436) | BACKGROUND | [31894106](https://pubmed.ncbi.nlm.nih.gov/31894106/) · [Expression of concern](https://pubmed.ncbi.nlm.nih.gov/32321869/) |

The notices apply to the cited papers. They do not automatically invalidate the registry studies. Only the first retraction appeared in the checked registry reference metadata. Join [registry references](registry-references.tsv) to the publication index by PMID and keep reference type and article status as separate fields.

Two examples show why the [protocol and analysis plan index](registry-documents.tsv) matters.

* [NCT04625803, analysis plan, page 2](https://cdn.clinicaltrials.gov/large-docs/03/NCT04625803/SAP_001.pdf#page=2) gives the planned sample size of 64. The registry's MSS/pMMR primary outcome uses eight participants as its denominator.
* [NCT05740566, analysis plan, page 1](https://cdn.clinicaltrials.gov/large-docs/66/NCT05740566/SAP_001.pdf#page=1) describes a combined safety analysis for three protocols. Check the study-specific survival analysis separately. The registry labels the [phase III results article](https://pubmed.ncbi.nlm.nih.gov/40454646/) BACKGROUND.

The [sharing statements](registry-sharing.tsv) include 970 studies reporting plans to share individual data. Of these, 561 list access criteria, 294 include a URL and 190 have both. Obtain current terms and any required approval from the study before using individual data. This collection contains no individual participant data from these plans.

## Which publication tables can support a new comparison?

The [workbook checks](workbook-checks.tsv) count sample and case labels separately. They describe the distributed tables and identify constraints on reuse. They do not assess whether the original authors handled a particular issue in their analyses.

| Question | Observation | How to use it |
|---|---|---|
| Are the plasma study's partitions independent by patient? | In [Fialkoff et al.](https://doi.org/10.1172/JCI202151), 17 of 93 SCLC patient labels occur in both train and validation. Of 76 SCLC validation samples, 33 are from patients also represented in training. In neuroendocrine carcinoma, six of 46 patient labels occur in both. | For an independent evaluation, split by patient before using repeat samples. Do not count the 441 plasma profiles as 441 people. Of 69 biopsy patient labels, one has no match on the patient sheet. |
| Does the MSS trial RNA subgroup reflect the response population? | [Bullock et al.](https://doi.org/10.1038/s41591-024-03083-7) report 148 treated and 101 response-evaluable patients. RNA inclusion is marked for 21 of 61 without a history of liver metastasis, 13 of 24 with active disease and six of 16 with treated disease. | Compare these denominators before generalizing from the 40 marked rows. A blank flag does not explain why RNA is unavailable. |
| Can the trial arms be joined without review? | [VELO](https://doi.org/10.1001/jamaoncol.2023.0655) has 24 paired entries among 46 baseline IDs. Baseline text agrees for all 24. One arm differs. The [correction](https://pubmed.ncbi.nlm.nih.gov/38386352/) addresses affiliations. | Resolve the arm before comparing groups. Keep the discrepancy visible in sensitivity analyses. |
| Does the mutation barcode identify the sample? | For [Giannakis et al.](https://doi.org/10.1016/j.celrep.2016.03.075), all 619 mutation barcodes match prefixes shared by tumor and normal sample IDs. The [correction](https://pubmed.ncbi.nlm.nih.gov/27760322/) updates Table S3. The publisher and PMC files have identical hashes and 331,423 mutation rows. | Use the prefix for case linkage. For specimen identity use the full sample key and the sample type. The portal agrees on all 438 MSS, 91 MSI-high and 90 missing statuses. |
| Are serial analyte readings exact? | Across two [PERMAD](https://doi.org/10.1371/journal.pone.0304324) tables, 11,361 of 79,152 analyte cells carry inequalities. Both first columns restart at one. | Retain limits and qualifiers. Resolve sample timing before counting people. |

The SCLC plasma [access review](plasma-access.tsv) links the two EGA policies to their controlled datasets. Both restrict use to noncommercial research. We excluded these sequence files. [dbGaP phs003628](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003628) directs users to [phs004200](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs004200) for eight samples. Do not add the two consented-subject counts as if they were independent. No controlled files were acquired.

## Which MSS cases support a matched analysis?

The [GDC project inventory](gdc-projects.tsv) and the [MSI crosswalk](gdc-msi.tsv) distinguish a clinical label matched across sources by case ID from an RNA and protein match on a single GDC sample ID. Use the smaller denominator for the question being asked.

| Study | Primary RNA cases labeled MSS | Same primary sample also has RPPA | Primary and normal RNA in the same case |
|---|---:|---:|---:|
| [TCGA-COAD](https://portal.gdc.cancer.gov/projects/TCGA-COAD) | 123 | 78 | 10 |
| [TCGA-READ](https://portal.gdc.cancer.gov/projects/TCGA-READ) | 66 | 50 | 3 |
| [CPTAC-2](https://portal.gdc.cancer.gov/projects/CPTAC-2) | 81 | No RPPA in this extract | No normal RNA in this extract |

MSI_STATUS comes from the [TCGA 2012 publication](https://www.cbioportal.org/study/summary?id=coadread_tcga_pub) and [CPTAC 2019](https://www.cbioportal.org/study/summary?id=coad_cptac_2019) annotations in cBioPortal. The table uses exact case matches with a colorectal primary site. Three TCGA-READ cases have a different or unknown site. We left MSI-L as a separate category. We did not use missing annotations, binary clinical fields or numerical MSI scores to assign MSS.

Several other filters change the interpretation.

* **Paired tissue.** Across MSI categories, 41 TCGA-COAD and nine TCGA-READ cases have primary and normal RNA. For [group summaries](gdc-groups.tsv) we required ten contributing cases per project and feature. Only TCGA-COAD meets that threshold for a paired MSS comparison. Normal tissue from a cancer case can differ from tissue from a healthy donor.
* **Laboratory models.** [HCMI-CMDC](https://portal.gdc.cancer.gov/projects/HCMI-CMDC) has 62 colorectal cases with both tumor and model RNA. Of those, 39 have primary tumor and 25 have metastatic tissue. Two cases occur in both groups. These case links cannot establish which tumor portion gave rise to a model.
* **Lung histology.** The GDC search for lung site and a recorded small-cell morphology returned six cases in four projects. Some have multiple diagnoses. Do not assign SCLC or pool these cases based on the search alone.
* **Feature availability.** The 1,226 [RNA files](gdc-files.tsv) all contain MITD1 as ENSG00000158411.11. Neither LINC03112 ID used in the GTEx comparison occurs in this version of the gene model. Gene totals cannot resolve the proposed RNA event in conjecture 322.

[Reproduce the measurements](reproduce/README.md) · [File types](gdc-types.tsv) · [Source queries](gdc-inputs.tsv) · [RPPA antibody IDs](gdc-antibodies.tsv)

## Does the pathology image represent the RNA sample?

The [GDC slide comparison](slide-coverage.tsv) follows public sample and portion identifiers. A diagnostic slide may come from the same case as a molecular assay while representing different tissue. The distinction changes the size of the matched set.

| TCGA cases with an explicit MSS label | Colon project | Rectal project |
|---|---:|---:|
| Primary RNA and a primary diagnostic slide in the same case | 123 | 66 |
| Primary RNA and a diagnostic slide from the same sample | 0 | 0 |
| Primary RNA and a tissue slide from a matching, unambiguous portion | 123 | 66 |
| Tissue slide, RNA and RPPA from the same primary sample | 78 | 50 |
| All three from the same portion | 0 | 0 |

The 128 cases with three same-sample assays have separate RPPA portions. Keep the original level of linkage when evaluating a tissue model. The numbers above use colorectal primary sites and the MSS case labels described above. They exclude the HCMI model project, where 56 primary and 26 metastatic cases have a [matching tissue slide and RNA portion](https://portal.gdc.cancer.gov/projects/HCMI-CMDC). A case can contribute to both HCMI counts.

**How much can two sections differ?** For 168 MSS cases with RNA and eligible TOP and BOTTOM sections, we compared the submitted percentage of tumor nuclei within each matched portion. The absolute difference, averaged across qualifying portions per case, reached 10 percentage points in 63 cases and 20 points in 16. Both thresholds describe variation in the source annotations. They are not quality cutoffs or estimates of biological change. The [section comparisons](slide-variation.tsv) also cover tumor cells, necrosis, normal cells, stroma and lymphocyte infiltration.

**Which links need extra care?** In the three projects, 35 slides have more than one portion link. Six [legacy section labels](slide-legacy.tsv) disagree with the current record. All six have multiple portion links. The section comparison excludes all slides with more than one portion. The [source list](slide-inputs.tsv) and [reproduction steps](reproduce/README.md) preserve the input checks and an independent SQL calculation.

### How much storage and reader support do the slides require?

The [image manifest](slide-images.tsv) covers 2,181 SVS files totaling 655,714,753,718 bytes. These counts cover the selected projects across specimen types and MSI groups. They are wider than the paired MSS analysis. The [OpenSlide format notes](https://openslide.org/formats/aperio/) describe the two JPEG 2000 codes found here.

| Project | Slide type | Images | GB | BigTIFF | JPEG 2000 |
|---|---|---:|---:|---:|---:|
| HCMI-CMDC | Tissue Slide | 209 | 72.16 | 72 | 118 |
| TCGA-COAD | Diagnostic Slide | 459 | 283.67 | 0 | 351 |
| TCGA-COAD | Tissue Slide | 983 | 160.84 | 0 | 288 |
| TCGA-READ | Diagnostic Slide | 166 | 79.48 | 1 | 132 |
| TCGA-READ | Tissue Slide | 364 | 59.57 | 0 | 112 |

550 images have 240-pixel square tiles. The other 1,631 have 256-pixel tiles. Read each tile size from the file. In 508 images the product of width and height reaches at least 2³². Use 64-bit arithmetic for pixel counts.

Two bounded requests per image checked 4,501,584 bytes in total. The headers establish the dimensions and declared compression of the first image directory. Full-file checksums come from GDC. Image quality and pixel decoding remain untested.

## Can paired tissue sections serve as independent tests?

The [original CRC Visium deposit](https://doi.org/10.5281/zenodo.7760264) and its [CELLxGENE release](https://cellxgene.cziscience.com/collections/68cba939-4e72-4405-80ef-512a05044fba) describe the same 14 sections from seven donors. Keep each pair in one evaluation split. The [paired comparisons](cms-comparisons.tsv) show why. For each section we pooled counts across annotated spots and divided by the total. Two sections have distance zero when those gene shares match exactly.

| Sections compared | Number of pairs | Median total variation | Range |
|---|---:|---:|---:|
| Same donor | 7 | 0.078 | 0.038–0.096 |
| Different donors | 84 | 0.249 | 0.183–0.403 |

Each section contributes to multiple comparisons. These descriptive distances can reflect sampling, composition, anatomical site, library depth and processing as well as donor differences. A spot can contain multiple cells. The CMS labels do not establish microsatellite status.

**Match identifiers before combining matrices.** Only three of 35,459 common Ensembl IDs occupy the same row in both formats. Labels differ for 12,259 common IDs. On the shared IDs and all 69,888 array positions, the two sources agree at every one of 2,478,158,592 entries, including zeros and off-tissue values. The original data retain another 1,142 features. The atlas has 18 other IDs.

The [feature check](cms-features.tsv) finds MITD1 counts at 4,704 of 19,484 annotated positions, including at least one position from each section. A gene total cannot adjudicate [conjecture 322](https://conjectures.claude.com/genome-gazing/322). Neither feature list includes the LINC03112 ID from [conjecture 25](https://conjectures.claude.com/genome-gazing/25). Its measurement is unavailable.

[Sections](cms-sections.tsv) · [Original pathology categories](cms-pathology.tsv) · [Input files](cms-files.tsv) · [Rebuild and query](reproduce/README.md#check-the-original-colorectal-tissue-sections)

## Matching specimens in the colorectal atlas

The [integrated atlas](https://datasets.cellxgene.cziscience.com/4a8b9568-965e-46b8-a427-baab6bf018e5.h5ad) includes 3,790,266 observations from [45 studies](atlas-inputs.tsv). Of these, 844,673 are marked secondary. Another 78,954 primary cells have a log-normalized source matrix. Of the remaining 2,866,639 primary raw-count cells, 2,857,465 fall into groups of at least ten. The source label `MSS` occurs on 1,524,302 primary observations, including normal, tumor and other specimen types. Only 428,321 of them also carry an explicit `pMMR` label.

Two matched analyses use primary raw counts, require an explicit MSS label and retain pMMR and unassigned MMR in separate groups. Each donor contributes at least ten cells on both sides of each comparison. A group must have three or more matched donor labels. The same donor may contribute to multiple groups.

| Comparison | Coverage | Interpretation |
|---|---|---|
| [Tumor and normal specimens](atlas-paired-mss.tsv) | 50 donor labels, 8 studies, 69 groups, 222,482 cells | Match the donor, tissue, anatomic region, treatment status, study, assay, MMR and cell annotations. Cancer-cell labels are excluded. A normal-labeled specimen from a cancer study need not be a healthy population control. |
| [Liver metastasis and colorectal tumor](atlas-paired-liver.tsv) | 37 donor labels, 3 studies, 57 groups, 286,445 cells | Preserve the colorectal sites represented in each group. Match the other factors and retain cancer-cell labels. Organ, sampling and disease site change together. |

[Rebuild the paired summaries](reproduce/README.md) to compare per-donor RNA detection. Deltas describe the mean within-donor difference. They do not estimate a treatment effect. These comparisons reuse part of the same atlas.

Three checks matter when combining studies.

* [Study reuse](atlas-geo.tsv). All 813 assigned GEO sample accessions matched one series in the checked set. The Lee component shares 60 labels with the inputs of another integration. Splitting by atlas name can leave the same specimens in two datasets.
* [Cell labels](atlas-cell-checks.tsv). For [Qi et al.](https://doi.org/10.1038/s41467-022-29366-6), the 53,564 atlas cells all matched the published workbook using library plus barcode. The workbook has 539 additional cells. Original RNA and feature counts agree exactly with `total_counts` and `n_genes_by_counts`. Summing the atlas raw matrix produces smaller counts for 47,571 cells. For [Borràs et al.](https://doi.org/10.1038/s41421-023-00605-4), only 41 distinct Random ID values occur in 63 patient rows. The internal workbook keys are distinct.
* [Status fields](atlas-label-checks.tsv). In the Chen component, 56,883 primary cells from one donor label say MSS and dMMR. Another 37,206 from a different label say MSI and pMMR. Neither field is explicit in the checked GSE236581 sample metadata or cell table. Keep the discordant combinations visible and check the original assessment before resolving them.

## Why the GTEx release and full gene ID matter

[GTEx v10](https://gtexportal.org/api/v2/metadata/dataset?datasetId=gtex_v10) and [v11](https://gtexportal.org/api/v2/metadata/dataset?datasetId=gtex_v11) report the same 946 subjects and 19,788 RNA-seq samples. Their junction files have identical sets of sample labels. Reanalysis with another annotation can change the reported feature set without adding an independent cohort.

* **Conjecture 25.** The GTEx input cites `ENSG00000289007`. In GENCODE v39, GTEx separates the X entry `ENSG00000289007.1` from `ENSG00000289007.1_PAR_Y`. In v47, [the X entry](https://rest.ensembl.org/lookup/id/ENSG00000289007?content-type=application/json) and [the Y entry](https://rest.ensembl.org/lookup/id/ENSG00000292360?content-type=application/json) share the symbol LINC03112. Retain chromosome, annotation and full versioned ID. The GTEx median junction API returns 11 distinct junctions for the v10 X gene and 34 for v11 across the same 54 tissue groups. These are represented features, including zero medians. No inference about translation follows.
* **Conjecture 322.** The MITD1 gene ID remains `ENSG00000158411.11` and each version has 13 distinct junctions per tissue. The normal-tissue comparison alone cannot confirm or exclude a tumor RNA event.
* **Sample accounting.** The 19,616 standard tissue columns and 172 laser capture microdissection columns form disjoint sets. Their union matches all 19,788 v10 read-count labels. Three microdissection GCT files report 174 columns, including Name and Description. Every data row has 172 measurements. Keep the 14 additional compartment columns in the median matrices distinct from the 54 standard groups.

The [exact-ID check](conjecture-features.tsv) found no column for the X identifier in any of 149 selected CELLxGENE versions. One liver perfusion matrix contains five positive rows out of 75,091 for the Y identifier. Missing columns cannot be interpreted as measured zeros or assigned to the other chromosome. MITD1 has positive gene counts in all 149 versions. These gene-level results cannot test translation or resolve RNA excision.

See [GTEx file checks](gtex-files.tsv), [feature coverage](gtex-annotations.tsv) and [response hashes](gtex-api-checks.tsv). Check current [GTEx terms](https://www.gtexportal.org/home/aboutAdultGtex) before reuse and cite the [GTEx Consortium](https://doi.org/10.1126/science.aaz1776).

## Which model and tissue measurements can be compared?

The [Broad Institute DepMap 24Q2](https://doi.org/10.25452/figshare.plus.25880521.v1) and [24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1) releases both list 81 SCLC models. [Comparing the identifiers](model-labels.tsv) shows only 76 still carry that label. Five earlier models are now classified as SMARCA4-deficient undifferentiated tumor and five SCLC models were added. The 90 colorectal adenocarcinoma labels remain in 24Q4 alongside six new ones.

| 24Q4 disease label | Models | Default RNA | Absolute copy number | Both and a numeric MSI score |
|---|---:|---:|---:|---:|
| SCLC | 81 | 59 | 65 | 47 |
| Colorectal adenocarcinoma | 96 | 84 | 70 | 65 |

A numeric model MSI score alone cannot establish a clinical MSS diagnosis. Use [assay coverage](model-coverage.tsv) and [column exceptions](model-coding-flags.tsv) before selecting a panel. Across releases, the two RNA matrices agree within 10⁻¹⁰ at every [matched position](model-releases.tsv). In the absolute copy number matrix, 995,653 positions across 448 models differ by more than that amount. For 263 of those models, the default DNA profile ID stays the same. Keep the release with every value.

[Human Protein Atlas](https://www.proteinatlas.org/) v26.0 adds [tissue and cancer staining](hpa-files.tsv) for the same 13,277 gene IDs. The colorectal table has five to twelve scored patients per gene, without MSI status. The lung label covers multiple histologies. The [CPTAC analysis](https://www.proteinatlas.org/humanproteome/cancer/method) uses unpaired comparisons. Its 7,215 colon adenocarcinoma entries reuse PDC000116.

Among 57 SCLC lines in the HPA register, [Cellosaurus IDs](hpa-model-links.tsv) link 55 to DepMap 24Q4. Only 50 retain the same disease group, including 45 with a default RNA profile. Of 63 HPA colorectal lines, 58 match the colorectal group and 57 also have RNA. The current file contains 1,206 lines. The [method description](https://www.proteinatlas.org/humanproteome/cell+line/method) describes a smaller combined collection. Use the file-specific register for this comparison.

Cite the relevant DepMap release, [Human Protein Atlas study](https://doi.org/10.1126/science.1260419), [cancer atlas study](https://doi.org/10.1126/science.aan2507) and the respective [file URLs and publications](hpa-files.tsv). These tables summarize source data and provide new comparisons. See [HPA terms](https://www.proteinatlas.org/about/licence) for third-party exceptions.

## Are the SCLC model measurements independent?

The [NCI Small Cell Lung Cancer Project](https://sclccelllines.cancer.gov/sclc/downloads.xhtml) publishes current and obsolete files side by side. Use the [manifest](nci-files.tsv) to identify the checked bytes. The project describes the current edition as December 2019. Its response archive is named 22 December 2021.

* **Model identity.** Of 76 dictionary entries, 70 appear in the response table and 67 of those carry the NCI SCLC label. [Cellosaurus 57.0](nci-labels.tsv) lists lung small cell carcinoma for 59 of the 67. Of the 67, 51 have an RRID match in [DepMap 24Q4](nci-depmap.tsv), and 42 have matching SCLC labels across the three sources. This is a concordance screen. Check lineage and histology before use. NCI-H1876 and NCI-H1882 have the same origin, and COR L88 has no column in the NCI probe archives.
* **Historical labels.** The fixed-name transcript table changes the SW 1271 and NCI-H2066 headers and preserves all 18,690 data rows. The [microRNA comparison](nci-mirna.tsv) finds 800 changed labels in each direction. For these two labels, GSE73161 values are closer to the obsolete NCI edition. The GEO matrix and its own annotation supplement agree in all 60,000 positions. Preserve the version of each file and avoid applying the correction a second time.
* **Response limits.** Of [43,304 fitted curves](nci-response.tsv), 24,061 give a lower bound and 511 give an upper bound. There are 36,789 measured line–compound pairs, including 1,932 with repeat experiments. The NCI releases use different experiment IDs. Matching the compound and all six fit fields identifies 43,056 unique pairs of records. Of these, 557 changed labels in each direction between SW 1271 and NCI-H2066.
* **Probe selection.** The archive linked as *after filtering* has 866,091 unique probes. The link labeled *prior to filtering* has 760,637. These are the reverse of the two counts stated on the NCI download page. The smaller file is an exact subset by probe key and value fields. Verify the intended filtering with the data provider before using that distinction. Read both ZIPs as streams. The member paths include parent-directory components.
* **Replicated files.** All 66 larger-table NCI profiles match [GSE145156](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE145156) on 57,161,439 numbers and 567 jointly missing entries. The [column comparison](nci-epic.tsv) identifies four matches with names that differ even after removing punctuation and ignoring letter case. These include DMS 273 versus DMS 237. Content agreement cannot authenticate the biological source.

## Is the validation set independent?

A repeated array can have a different accession, a different compressed-file hash and a different expression vector. Across [five colorectal archives](array-archives.tsv), we checked 686 raw array files. All 197 comparisons based on published sample references had the same uncompressed CEL digest. None had the same gzip digest. These include 43 comparisons within groups of three, so the links account for **at least 154 repeated files**. See the [comparison counts](array-duplicates.tsv) and [counting rules](TABLES.md#colorectal-array-reuse).

* [GSE75316](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75316) has 59 profiles including 48 MSS. All 59 occur in GSE13067 or GSE14333 and 43 occur in both. Of those 43, 35 have an MSS label in GSE75316.
* [GSE75315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE75315) includes all 52 arrays referenced from GSE63624. Twelve patient labels recur in GSE75316 on a different platform. All 12 agree on microsatellite category. These are label matches across platforms.
* [GSE72970](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72970) combines GSE72968 and GSE72969. All 6,779,700 processed entries matched their components exactly.

## Which protein measurements are usable?

The [proteomics review](PROTEOMICS.md) covers 17 projects, including [31 quantitative tables](protein-matrices.tsv) from 11. The review checks file and model labels, tissue and patient denominators, repeated measurements and [differences between processing versions](protein-reuse.tsv).

For [conjecture 322](https://conjectures.claude.com/genome-gazing/322), eight projects contain an MITD1 gene label. In PXD031705 only one of 340 linked specimens has a positive value for that protein group. In PXD030422 none of the linked individual-level ratios are finite. Check [detection](protein-detection.tsv) and [sensitivity to zeros](protein-lfq.tsv) before interpreting an apparent absence. Protein-group measurements cannot identify the proposed RNA excision.

## Can the two viability screens validate one another?

The Broad Institute's [PRISM Repurposing 19Q4](https://doi.org/10.6084/m9.figshare.9393293.v4) and [20Q2](https://doi.org/10.6084/m9.figshare.20564034.v1) datasets share many measurements. After exact model and treatment matching, [the release comparison](prism-releases.tsv) found **7,809,862 identical numeric measurements**. Missingness also agreed at every compared position. The later release cannot serve as an independent test set for these measurements.

| PRISM release and screen | Matched models with data | SCLC in DepMap 24Q4 | Colorectal adenocarcinoma in DepMap 24Q4 |
|---|---:|---:|---:|
| 19Q4 primary | 568 | 7 | 35 |
| 20Q2 primary | 568 | 7 | 35 |
| 19Q4 secondary | 480 | 5 | 27 |
| 20Q2 secondary | 727 | 22 | 38 |

The [panel](prism-panel.tsv) includes 66 distinct laboratory models assigned to either group in DepMap 24Q2 or 24Q4. Five of these models changed classification. The 188 rows in this panel count screen and release appearances. Keep all rows from each model together. PRISM is a pooled viability assay. The source tables do not establish treatment history, acquired resistance or patient benefit. A clinical MSS label cannot be inferred from the model name.

[Source files and attribution](prism-files.tsv) · [Assay checks](prism-matrices.tsv) · [Fitted curves](prism-curve-checks.tsv) · [Rebuild the panel](reproduce/README.md)

## From Claude Conjectures to data

[Anthropic's announcement](https://www.anthropic.com/conjectures) describes candidate discoveries. The [public catalog](https://conjectures.claude.com/) linked to [Genome Gazing](https://conjectures.claude.com/genome-gazing) at review time. We checked every canonical page, reviewed the titles and descriptions, then [scanned the full text and links](conjecture-screen.tsv) for archive identifiers. Both passes returned the same HTML digest for every page. Numbering is sparse. The [screen](conjectures.tsv) contains 270 pages. Of these, 236 contained at least one candidate identifier in the checked formats. We selected 26 for closer reading. Ten yielded relevant source links. Other pages remain in the screening log without an inference about their validity.

The [reading index](conjecture-topics.tsv) has a row for every page, including the 244 outside program scope. Search by broad title theme or organism group. We also wrote short descriptions for the 26 closer reads. In a fresh check of the official index the same 270 IDs and titles were present. On pages 31–34, Anthropic prefixes the page title with “Experimentally supported.” That label belongs to the publisher. None of those four pages is a source map for the two human cancer programs. Absence of a prefix carries no inference about the evidence.

The [MassIVE file listings](massive-listings.tsv) show why a reference must retain its species and measurement type. Conjecture 25 cites both a developing mouse lung series and a rat brain imaging series. The mouse study lists 42 same-name, same-size pairs across two peak collections. Count biological specimens from the study design.

The [114 links](conjecture-sources.tsv) cover 106 distinct catalog IDs. There are 76 direct identifier links, seven references to named resources and 31 additional context links. Each cited identifier was found in the page text and checked against the catalog. A named reference requires separate version confirmation. These links document source selection. No biological claim is established by a link, accession match or expression count.

| Page | Why the source is useful | Limit on inference |
|---|---|---|
| [25](https://conjectures.claude.com/genome-gazing/25) | Compare LINC03112 expression context across RNA, ribosome-associated and brain proteomics studies, including the H9 neural series. | A conserved sequence or a transcript alone cannot confirm translation. Preserve the distinction between PRIDE and Panorama Public. |
| [26](https://conjectures.claude.com/genome-gazing/26) | GSE261866 supplies a human inflammation background from lupus and healthy neutrophils. | Bulk counts alone cannot resolve an RNA junction or its protein product. |
| [144](https://conjectures.claude.com/genome-gazing/144) | Compare the reported stress-associated chimeras against handling, readthrough and normal-tissue controls. | GSE335237 sample labels identify HCT116 while the design mentions HEK293. Resolve the deposit discrepancy before reuse. |
| [152](https://conjectures.claude.com/genome-gazing/152) | The [Icelandic dataset](https://doi.org/10.5281/zenodo.14025565) gives parental-origin context for short duplications. | Its variant table has 677,239 rows and 9,651 distinct proband labels. The header reports 9,652 probands. Resolve the denominator by question. |
| [281](https://conjectures.claude.com/genome-gazing/281) | Human heart and muscle studies supply tissue context for an apparent frameshift and splice interpretation. | Population frequency, transcript usage and clinical classification are separate questions. |
| [290](https://conjectures.claude.com/genome-gazing/290) | Trace MC38 through [Cellosaurus](https://www.cellosaurus.org/CVCL_B288), the cited expression studies and [Schrörs et al.](https://doi.org/10.3389/fimmu.2023.1102282) | The independent two-stock comparison supports a provenance warning. The proposed count of four or more origins remains unresolved. |
| [292](https://conjectures.claude.com/genome-gazing/292) | Three cited population studies and a companion study provide circulating 6-bromotryptophan measurements. | Population associations alone cannot establish an enzyme mechanism or a tumor protein modification. |
| [300](https://conjectures.claude.com/genome-gazing/300) | Germline and developmental small RNA background helps distinguish tissue and species context. | Expression does not establish genomic inheritance. |
| [304](https://conjectures.claude.com/genome-gazing/304) | Compare fractionated RNA and cell-line backgrounds for the editing hypothesis. | RNA counts do not establish an inherited DNA change. |
| [322](https://conjectures.claude.com/genome-gazing/322) | Compare the T24 libraries, the SW480 screen and the six-column MITD1 table in GSE214635. | Gene totals cannot resolve RNA excision. A shared ENCODE umbrella identifier alone was insufficient for a study match. |

## Use the review

Join the TSVs by `catalog_id` to `id` in the current [index](../../index.json). Use [the data dictionary](TABLES.md) for definitions and source terms. The [reproduction guide](reproduce/README.md) links source manifests, scripts and data checks. Keep the source accession, sample or participant unit, patient overlap, tissue type, assay and release date with every analysis. Use `commercial_use` and the current provider terms before acquisition. An accessible URL alone establishes no right to redistribute data.

ClinicalTrials.gov data are sponsor submitted. Source attribution goes to ClinicalTrials.gov, U.S. National Library of Medicine. Retrieved 28 December 2026 and transformed into counts. See [terms](https://clinicaltrials.gov/about-site/terms-conditions). This review supplies research metadata and makes no clinical recommendation.
