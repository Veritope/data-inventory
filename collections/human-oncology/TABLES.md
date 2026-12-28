# How to use the review tables

All tables are UTF-8 TSV files. Empty cells mean unreported, unchecked or inapplicable. Preserve empty values when importing. Identifiers such as a GEO series, an NCT record and a file version describe different units. The catalog's [schema](../../SCHEMA.md) governs the main dataset records.

## Finding a source

Run this example at the repository root to look up the records behind the MC38 conjecture and see their relationship to the claim.

```python
import csv
import json
from pathlib import Path

index = {r["id"]: r for r in json.loads(Path("index.json").read_text())}
root = Path("collections/human-oncology")
with (root / "conjecture-sources.tsv").open(encoding="utf-8", newline="") as f:
    for link in csv.DictReader(f, delimiter="\t"):
        if link["conjecture_id"] != "290":
            continue
        r = index[link["catalog_id"]]
        print(link["relationship"], r["name"], r["landing_url"])
        print(r["license"], r["caveats"])
```

| Table | Unit and interpretation |
|---|---|
| [datasets.tsv](datasets.tsv) | One row per reviewed record. The pre-existing GSE108989 entry keeps the catalog ID gse108989-zhang-crc-tcells. Its former duplicate geo-gse108989-crc-t-cell-lineage resolves to this entry. Group describes the route of review, which can include several kinds of evidence. This is a dated snapshot. Consult the live catalog for later corrections. |
| [conjectures.tsv](conjectures.tsv) | One row per official public page at screening. Append the ID to `https://conjectures.claude.com/genome-gazing/`. SHA-256 covers the page HTML. Four page titles had an extra status prefix. The other 266 agreed exactly after trimming surrounding whitespace. |
| [conjecture-screen.tsv](conjecture-screen.tsv) | One row per page in the second pass. Counts cover distinct accession-shaped strings within each page across visible body text and link targets. The scan separates runs, studies, projects, GEO series, proteomics, GWAS and dbGaP identifiers. The repeat digest links to the original snapshot. |
| [conjecture-sources.tsv](conjecture-sources.tsv) | One row per page and catalog record. `cited_accession` means a literal identifier, including the DOI and cell line identifier. `cited_reference` identifies a named resource. `same_study_companion`, `independent_context` and `model_context` are additional review links. An empty citation key means the link was supplied by this review. |
| [study-links.tsv](study-links.tsv) | Selected relationships with evidence and the matching unit. `shared_accession` is an exact identifier intersection. `external_label` uses a cross-reference supplied by the study. A partial label match needs adjudication. A companion or shared population flags possible reuse without asserting one-to-one matching. |
| [shared-publications.tsv](shared-publications.tsv) | Catalog ID and PubMed ID pairs where the same PMID appears in two or more records and at least one was reviewed here. Includes pre-existing entries. A shared publication is a screening clue. Different publications may also share patients. |

The full-page pass found 8,706 page–identifier pairs or 8,421 distinct candidate strings across 236 pages. The check includes SRR, ERR, DRR, SRP, ERP, DRP, PRJNA, PRJEB, PRJDB, GSE, PXD, MSV, GCST and phs patterns. It excludes free-text names and DOI citations. Repeated runs can belong to the same study. A pattern match has no implication for validity, access or relevance.

The 270-page screen includes 244 outside this review's scope, 16 closer reads retained as context and ten linked to selected sources. Priorities were human tissue and clinical data, anomalous RNA or protein evidence, population references and model identity. Screening did not attempt to reproduce each analysis or collect every cited experiment.

## Verification and rights

The 568 records include 81 marked CC0 1.0, 49 marked CC BY 4.0, nine carrying EBI terms, 22 with GTEx terms and 407 with unresolved dataset reuse terms. Of these 568 records, 566 have public programmatic endpoints. The Broad colon study requires registration for downloads. The dbGaP trial has a public metadata endpoint and controlled participant data. Preserve attribution and any required notice of changes. Review dataset and file terms independently of open-access article terms. Access, programmatic availability and commercial reuse are separate attributes.

| Table | What was checked |
|---|---|
| [endpoint-checks.tsv](endpoint-checks.tsv) | 1,504 field checks across 1,254 distinct URLs for landing, download, API and license fields. Hash the UTF-8 URL in the corresponding catalog field with SHA-256 to reproduce the key. Multiple records can use the same URL. |
| [supporting-checks.tsv](supporting-checks.tsv) | Additional checks such as manifests, releases, design files and different ranges in one archive. URL digests avoid repeating long requests. Match to the field or source-specific file tables where available. |
| [geo-review.tsv](geo-review.tsv) | 234 GEO series with 17,282 sample records. Sample metadata widths agree with the series records. A sample can represent an array, a library or a specimen. |
| [geo-table-checks.tsv](geo-table-checks.tsv) | Complete compressed-file digests for ten supplements from seven GEO series. The 9,951,614 numeric positions exclude gene annotations. The first and last measurement columns use one-based inclusive positions. Repeated first-field values count excess occurrences. Decoder records the successful reader choice. Recheck the original encoding and units for each file. |
| [matrix-checks.tsv](matrix-checks.tsv) | 31 series matrices from 28 GEO records. Four have metadata headers only. The other 27 contain 171,215,327 feature-by-column positions. Alignment checks concern structure and identifiers. Missing values may occur within those positions. |
| [ena-manifests.tsv](ena-manifests.tsv) | 130 ENA projects with 7,527 unique runs. The listings include 12,662 FASTQ objects totaling 34,230,296,578,622 bytes. Thirty-four runs list no FASTQ. Project and secondary study accessions were reconciled with the archive XML. One gzip prefix per project matched the advertised size on the successful check. |
| [portal-review.tsv](portal-review.tsv) | 20 cBioPortal studies. Preserve sample endpoint, default sample list, linked patient and sequencing counts separately. |
| [single-cell-files.tsv](single-cell-files.tsv) | 194 versioned H5AD assets from 39 public CELLxGENE collections, covering 147,395,229,703 bytes as listed. File prefixes and release sizes were checked. The 12,304,242 source observations include 8,759,801 primary rows. These totals mix cells, nuclei and spatial spots and may overlap across studies. |
| [massive-listings.tsv](massive-listings.tsv) | Three animal studies. Each row summarizes one MassIVE file collection and lowercase extension from a checked listing. Of 314 entries, 84 form 42 pairs in different collections that share a basename and length. Those are candidates for duplicate content. Rate limits interrupted download checks. No raw or processed object was verified in full. |
| [proteomics-review.tsv](proteomics-review.tsv) | 53 PRIDE projects, 4,392 manifest file entries including 3,477 RAW entries. Thirty-two design audits cover 2,544 design rows. A repeated raw file label can occur for different fractions or channels. A deposit marked COMPLETE is a provider classification. |
| [supplement-files.tsv](supplement-files.tsv) | 157 selected objects in 51 articles, 474,394,864 bytes. Complete object hashes, versioned PMC Open Data URLs, DOI and PMID. For ZIP files the digest covers the outer file. Check the rights of each table before reuse. |

The [dbGaP study phs003178](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003178) requires authorized access. Its parent project PRJNA923099 and child PRJNA923100 refer to one trial. The 103 RNA runs and 56 exome runs in the child report have no public FASTQ links and are excluded from the 130 sampled project manifests. The trial supplements have a separate catalog entry.

ENA verification is limited to the manifest, study metadata and a sample object from each project. GSE204785 lists FASTQ for 39 of 66 runs, GSE310962 for five of eight and SRP511028 for 591 of 592. SRP473930 lists FASTQ for 23 of 26, including SRR26937779 and SRR26937780. One SRP511028 run has three file entries. An initial response for SRR17863691 returned an HTML directory index despite HTTP 206. A fresh request returned a gzip prefix with the expected total of 1,829,490,060 bytes. Check the type, range and checksum again at acquisition.

The endpoint ledger has 1,241 HTTP 200 and 263 HTTP 206 responses. `response_sha256` covers exactly the bytes checked. For HTTP 206, `content_range` gives the inclusive byte span and total object size. A prefix digest will differ from the complete file digest. A complete HTML or JSON response generally describes an object or a study. These tables contain metadata and verification results. They do not redistribute patient-level records or third-party source matrices.

## Verified expression files and study overlap

| Table | Reading the evidence |
|---|---|
| [expression-checks.tsv](expression-checks.tsv) | Complete SHA-256 and size checks for 149 H5AD versions in 42 collections, totaling 126,607,638,165 bytes. This covers every version with primary observations in the 194-file screen plus the Chan, Pelka and Moorman sources already cataloged. License applies to the specified CELLxGENE distribution. Verify rights separately for the original study archive. |
| [conjecture-features.tsv](conjecture-features.tsv) | Three rows per expression file. A case-sensitive stable ID match is required. `symbol_matched_ids` and `suffixed_ids` are separate diagnostics. Blank counts mean the exact feature is missing. A nonzero count can refer to a cell, nucleus or spatial spot. |
| [atlas-inputs.tsv](atlas-inputs.tsv) | One row per component study in atlas version 4a8b9568-965e-46b8-a427-baab6bf018e5. All 44 numeric PubMed IDs matched their DOIs in Europe PMC. The remaining study is the original atlas preprint. Study labels are preserved. Thirty-three studies have primary observations, of which 32 have primary raw-count cells. |
| [atlas-geo.tsv](atlas-geo.tsv) | Exact GEO sample ID checks against 29 series from 27 component studies. The 813 matched labels account for 2,405,392 atlas cells, including 1,994,095 marked primary. Three GEO series share a single catalog entry. Complete series metadata digests identify the checked versions. |
| [atlas-archive.tsv](atlas-archive.tsv) and [atlas-reports.tsv](atlas-reports.tsv) | Per-field checks of 1,151 entries containing 1,111 distinct identifiers. Accession prefixes specify the field used in the 24 ENA run reports. Of these entries, 1,090 matched a report and 58 more matched human ENA sample XML records only. Three SRX identifiers from the Ji 2024 PLoS Genetics study remain unresolved. A sample record alone gives no information about permission to download reads. |
| [atlas-label-checks.tsv](atlas-label-checks.tsv) | Two complete files for GSE236581. Its cell annotation file has 975,275 data rows and an unlabeled leading cell key. The 169 sample labels and 22 patient labels are source-side counts. Neither the annotation nor the sample metadata header provides an explicit MSI or MMR field. |
| [atlas-cell-checks.tsv](atlas-cell-checks.tsv) | Atlas minus original Qi workbook values. Of the barcode suffixes, 52,297 were unique in both datasets and established ten unambiguous library mappings. The remaining cells were joined within those libraries. Raw positive features count distinct nonzero columns per cell in the released raw matrix. See the [aggregate audit](reproduce/crc_atlas_sources.json). |
| [atlas-paired-mss.tsv](atlas-paired-mss.tsv) and [atlas-paired-liver.tsv](atlas-paired-liver.tsv) | One row per group eligible for paired comparisons. Row indices are zero-based within each output. Sample labels and donor labels can repeat across groups. Both comparisons use explicit MSS, known treatment status, assigned coarse annotation and matching donor, study, assay, MMR, treatment and both cell-type fields. The first also matches tissue and region. The second reports the set of colorectal tissues and regions separately. |

Across the 149 expression files, 10,642,859 input observations contain 9,324,160 primary rows. After applying assay, annotation and spatial filters and retaining groups with at least ten observations, there are 7,092,477 cells, 1,753,069 nuclei and 137,572 spatial spots in 11,838 groups. An independent raw-count check recomputed one group from each file. Of 11,280 non-spatial groups, 2,978 contain at least three donor labels with at least ten observations each. See [methods and credits](reproduce/README.md) for the grouping rules, donor weighting and additional overlapping summaries. These counts describe file coverage. Do not use them as independent sample sizes.

## GTEx source checks

* [gtex-files.tsv](gtex-files.tsv) lists 36 versioned objects in 22 catalog records, including alternative file formats and supporting analyses. The provider lists 99,662,669,770 bytes. Five GCT files passed complete size, provider MD5 and row-width checks. The other 31 have checked prefixes. The checked SHA-256 covers exactly `checked_bytes`. Provider CRC32C and optional MD5 use lowercase hex for the original object. Several v10 archives with a .tar suffix have gzip framing.
* [gtex-annotations.tsv](gtex-annotations.tsv) contains 24 coverage checks, each for one release, gene and measurement level. An API URL points to the first results page. Later pages appear in [gtex-api-checks.tsv](gtex-api-checks.tsv) with reference lookups and release metadata. Distinct pairs use the tissue ID and feature ID within the query. All copies of repeated pairs had identical records. Missing API rows and zero medians are separate cases. The bulk matrix ID identifies the related evidence type. The linked API responses are the sources for these feature counts.
* The 13,644 API rows contained 12,366 distinct pairs within their respective queries. In the v11 transcript responses, 558 rows repeated for each LINC03112 entry and 162 repeated for MITD1. All 324 gene-level medians across the six full gene IDs matched the 54 common tissue columns in the corresponding bulk tables. The additional 14 columns include tissue fractions. Of the 68 headers, 67 match exactly across versions. The terminal ileum aggregate uses `Lymphode` in v10 and `Lymphoid` in v11.

## Model comparisons and reference tissues

| Table | Meaning and limits |
|---|---|
| [model-files.tsv](model-files.tsv) | 23 CC BY 4.0 files, 3,313,919,722 bytes. The article checks identify the Broad DepMap Figshare+ records. The MD5 and SHA-256 values refer to each original file. Eleven files are from 24Q2 and twelve from 24Q4. |
| [model-matrices.tsv](model-matrices.tsv) | Six matrices with 329,222,216 numeric positions. All-gene expression uses profile rows and Ensembl columns. Coding expression and absolute gene copy number use model rows. Retain the complete column name where multiple symbols share a numeric gene ID. The two expression types use log₂(TPM + 1). |
| [model-coverage.tsv](model-coverage.tsv) | Distinct ModelID values per release and Oncotree group. RNA and DNA counts require a default profile for the given assay. Models in the other group have neither target label. Numeric MSI is a source field. No MSS threshold is applied. |
| [model-releases.tsv](model-releases.tsv) | Between releases, compare only the same row key and full column label. Exact equality is computed after conversion to double precision. The absolute tolerance is 10⁻¹⁰. A shared RNA profile and a shared model are different units. |
| [model-labels.tsv](model-labels.tsv) | 182 public laboratory models with a target label in one or both releases. Blank copy number counts mean the pair is unavailable. A matched value of zero means no comparisons exceeded the tolerance. Model names, cell-line IDs and assay profile IDs can change. |
| [model-coding.tsv](model-coding.tsv) and [model-coding-flags.tsv](model-coding-flags.tsv) | Within each release, compare the coding matrix with default all-gene RNA profiles. Use the 24Q4 gene mapping for both, remove only the trailing .0 from numeric Entrez IDs and require one-to-one links in both directions. Each coding matrix has 34 columns sharing 17 Entrez IDs and 35 additional columns without a unique match. Six of the 19,124 matched columns have differences above tolerance. Five of those also have symbol differences. Preserve all labels and values. |
| [hpa-files.tsv](hpa-files.tsv) | [Human Protein Atlas](https://www.proteinatlas.org/) v26.0. All 27 ZIP files passed checks of member name and width across 4,266,622 data rows. The 17 HPA primary tables contain 2,870,638 rows, including 516 rows of labels. Ten files draw on additional sources whose terms require review. Role identifies the selected file versus its supporting files. For tissue RNA the selected HPA-only download appears in the catalog’s agent access notes. File scope records the separate reuse boundary. |
| [hpa-model-links.tsv](hpa-model-links.tsv) | Exact Cellosaurus ID to RRID comparison for 120 HPA register rows in each of two releases. Disease labels are taken separately from each provider. The five 24Q4 SCLC discrepancies correspond to DepMap reclassifications. Missing identifiers remain unmatched. |

The [HPA license](https://www.proteinatlas.org/about/licence) calls for attribution including the specific original URL and publication. HPA primary tissue RNA excludes the combined GTEx reference. Preserve source reliability for staining. The normal tissue table has 177,697 calls marked Uncertain. Cancer category counts can refer to overlapping patients across markers. Region, localization, RNA abundance and staining measure different properties. HPA file URLs can change content between releases. Check the digest before reuse.

## PRISM assay coverage

The two [PRISM Repurposing releases](https://doi.org/10.1038/s43018-019-0018-6) were already cataloged. Their checks and derivatives extend the model comparison without increasing the reviewed dataset total.

| Table | Method and unit |
|---|---|
| [prism-files.tsv](prism-files.tsv) | All 33 versioned inputs, 2,195,696,241 bytes. File size, provider MD5 and SHA-256 were verified. The Figshare version API had empty license fields. Both version-specific DataCite records specify CC BY 4.0. Keep attribution to Broad DepMap, Steven Corsello, Mustafa Kocak and Todd Golub. |
| [prism-matrices.tsv](prism-matrices.tsv) | Twelve matrices cover 182,109,090 positions. Of these, 134,758,378 contain finite values, 47,350,710 are NA and two contain negative infinity. The latter occur at the same technical replicate key in the two primary screens. Raw intensity, replicate and collapsed measurements are related observations. |
| [prism-panel.tsv](prism-panel.tsv) | One row per selected appearance in a replicate-collapsed matrix. Require an exact source row-name match, a uniquely assigned model ID and a passed short tandem repeat (STR) identity check. Include a model when either DepMap release classifies it in one of the target groups. Matrix and panel row indices are zero-based within each release and screen. |
| [prism-releases.tsv](prism-releases.tsv) | Matching primary rows use the complete row name. For the earlier secondary release, prepend PR500_ to the original row name and require the same accepted model ID. Do not equate PR300_ and PR500_ records. Match the full treatment key. The all-model rows include the two disease subgroups. |
| [prism-curve-checks.tsv](prism-curve-checks.tsv) | 1,454,782 original fitted curve rows. Require the same row key and passed identity as the corresponding matrix. Keep the reported treatment and screen, curve limits and missing estimates. A missing IC50 cannot be substituted with zero. The provider README mentions convergence but the two checked CSV headers omit that field. |

For 20Q2 secondary data, 1,120 metadata rows give 879 distinct cell-line keys. Of 770 replicate-collapsed matrix rows, two lack a roster key, eight have conflicting identity fields and eight fail STR. The 752 accepted rows map to 727 distinct model IDs. Separately, 15,014 treatment records give 13,377 keys, nine absent from the 13,368 matrix columns. Repeated keys differ in compound plate. The comparison retains one measurement for each actual matrix column. In the 19Q4 secondary matrix, one of 481 accepted rows has no finite values.

## NCI Genomic Data Commons

| Table | Unit and interpretation |
|---|---|
| [gdc-inputs.tsv](gdc-inputs.tsv) | The 54 source queries or files used for the project counts and assay links. Each returned identical bytes in a second check. Keep case and sample records in a private working directory. |
| [gdc-projects.tsv](gdc-projects.tsv) | One row per screen and project. A case is a GDC case ID. An assay link follows the recorded aliquot for RNA and portion for RPPA back to a sample ID. Shared samples count exact intersections. A case can have several samples, with several files per sample. |
| [gdc-types.tsv](gdc-types.tsv) | All open file IDs grouped by screen, project, data type and format. A study-wide supplement may also include cases outside the screen. Counts and bytes are metadata totals. Only the expression assays and specified metadata were acquired. |
| [gdc-files.tsv](gdc-files.tsv) | 1,226 RNA and 500 reverse phase protein array files. All 5,185,756,542 bytes were checked against provider MD5 and size. SHA-256 covers the original TSV. RNA totals exclude the four count summary rows. The unmodified gene model token is v36 in 1,159 files and vv36 in 67. The ordered 60,660 IDs, names and gene types agree across all files. |
| [gdc-msi.tsv](gdc-msi.tsv) | Per-project counts by primary-site scope and exact external label. A single portal sample per portal patient allows an unambiguous label at the case level. Use patientId equal to the GDC case submitter ID. A missing label is absent. The clinical Biotab microsatellite_instability categories and PanCancer Atlas score coverage are independent columns. Counts of absent fields include projects without the indicated source. |
| [gdc-antibodies.tsv](gdc-antibodies.tsv) | One row per AGID. Laboratory IDs, catalog numbers and target labels are stable for each AGID. The set IDs can vary. The 17 shorter files have 247 antibody rows, the other 483 have 487. Among 239,420 present rows, 12,734 values are NA and 226,686 are numeric. Unrepresented antibodies are separate from present rows marked NA. |
| [gdc-groups.tsv](gdc-groups.tsv) | One row per summary group. Row numbers start at zero within each assay. The 27 RNA and 12 RPPA groups overlap. All includes cases without an MSI label. Paired differences subtract the reference from the target within each case. See the [reproduction guide](reproduce/README.md) for weighting. |

The colorectal query covers colon, rectum and rectosigmoid junction, plus the full TCGA-COAD and TCGA-READ projects. It returns 3,249 case IDs across 24 projects with 20,550 open files (704,071,344,811 bytes). A primary site alone does not establish histology. The separate lung screen uses Bronchus and lung plus recorded morphology codes 8041/3 through 8045/3. The lung search yields 126 open files. We retain its coverage checks separately and exclude them from the group summaries.

### Slide matching and pathology annotations

| Table | Unit and interpretation |
|---|---|
| [slide-inputs.tsv](slide-inputs.tsv) | Three open SVS manifests, three case queries with portion and section annotations, and four TCGA BioTab inputs. These ten records supplement the GDC source queries. Use the manifest for file size and provider MD5. |
| [slide-coverage.tsv](slide-coverage.tsv) | Full project rows cover every open slide in the two TCGA projects and the three-site HCMI-CMDC subset. Rows labeled colorectal repeat primary tumor coverage within the three sites. The all-status rows overlap the individual clinical labels. Counts use distinct image files, samples and cases. All assay match columns count cases with at least one match for the same sample type. |
| [slide-legacy.tsv](slide-legacy.tsv) | One row for each project and legacy key field. The tissue keys match 1,346 current slide IDs. Across these matches 8,076 field comparisons agree, including absent values. Of these, 6,593 are numeric. The 628 separate FFPE IDs have no exact match to current slide IDs. Do not infer missing diagnostic images from that key mismatch. |
| [slide-variation.tsv](slide-variation.tsv) | Absolute TOP minus BOTTOM differences in percentage points. Use only images with a single portion link, one such section of each type on that portion, two numeric field values and primary tumor tissue from a colorectal site. First average absolute differences over eligible portions within case. Then report the mean and median across cases, requiring at least ten per row. The RNA subset requires a common portion ID. |

In the coverage table, the suffixes same, sample, portion and unique refer to a common case, a common sample, at least one common portion and a common portion via a slide with exactly one portion link. The triple column requires both RNA and RPPA from the same sample as the slide. The triple unique column also requires an unambiguous RNA portion match. None of the RPPA measurements share a slide portion. Section fields are pathologist annotations. No inference from image pixels is used.

## Registry-linked publications and reuse

| Table | Definition |
|---|---|
| [registry-articles.tsv](registry-articles.tsv) | One row per versioned PMC XML file in a targeted screen from the original 8,420 study records, covering 661 registry-cited open-access articles with PMCID and DOI. We included 55 linked to individually reviewed trials and 606 additional papers flagged for supplements, linked as RESULT or DERIVED, with SCLC or colorectal title wording. The set is a discovery screen, including some tangential matches. |
| [workbook-checks.tsv](workbook-checks.tsv) | Forty-three aggregate checks. The matched field is a count in the stated unit relative to the stated denominator. Overlapping subsets and checks on the same entries cannot be summed. PERMAD uses numbered rows and the 102 named analyte columns per workbook. |
| [workbook-inputs.tsv](workbook-inputs.tsv) | File hash, byte count, retrieval date and path expected by the checker. In the plasma row the URL points to the parent article and the hash covers the named private working copy of the supplementary workbook. Never publish the working copy. |
| [correction-checks.tsv](correction-checks.tsv) | The PMC notices for the VELO and Dana-Farber studies and the digest of the publisher's Dana-Farber workbook. The identical PMC copy appears in [supplement-files.tsv](supplement-files.tsv). |
| [plasma-access.tsv](plasma-access.tsv) | Public metadata for the EGA studies, datasets and access policies plus dbGaP study records. An exclusion is a use decision for this review. The older EGA dataset reports 271 samples in its count field and 268 in its description. Check the release before using either figure. |

The article screen recorded the first matching Creative Commons string in the XML license section. Where this indicated CC BY 4.0 or 3.0, the scan checked for links ending in common workbook, delimited table, text or archive extensions. Of 360 XML files screened for such links, 45 had at least one, with 94 candidate file names in total. Empty candidate counts indicate no scan. The file count excludes PDF and word-processing supplements and can include files with no usable data. The rights of each data object still require separate verification.

## Clinical evidence

| Table | Definition |
|---|---|
| [registry-coverage.tsv](registry-coverage.tsv) | Counts of candidate interventional records by condition or title mention, MMR wording and overall status. Each NCT ID contributes once. |
| [trial-screen.tsv](trial-screen.tsv) | The original focused result screen of 361 studies, including three observational studies. It overlaps the broader interventional search at 358 NCT IDs. The `catalog_id` field identifies the records cataloged in that original pass. |
| [trial-review.tsv](trial-review.tsv) | 62 individually reviewed trial records. Enrollment retains its reported type. Primary, posted and unposted counts are outcome definitions. Measurement rows and event groups have different units. |
| [observational-denominators.tsv](observational-denominators.tsv) | Eight selected observational records, 20 primary definitions and 28 group denominators. These values come from the first overall participant denominator of each outcome, before class breakdowns. Verify the referenced result module and analysis population before interpretation. The API digest covers the individual record query in the catalog. |
| [registry-instruments.tsv](registry-instruments.tsv) | The NCT06656936 plan points to a Dataverse collection. The repository API listed two published survey deposits. Each release had one publicly downloadable PDF with matching provider MD5. The association concerns a repository link only. The survey respondents and trial population cannot be equated. |
| [observational-studies.tsv](observational-studies.tsv) | Study design, sampling, registry flag, specimen retention, outcome availability and scope for each observational match. Blank retention or registry fields indicate absent information. A patient registry flag is separate from an IPD sharing plan. |
| [outcome-checks.tsv](outcome-checks.tsv) | One row for each of 9,420 result outcome definitions across 1,210 studies. Join on NCT ID and the one-based outcome index in the results module. The range spans denominator entries with unit `Participants`, including zeros, class-specific entries and repeat measures. It is descriptive and must never be summed into a population count. `nonparticipant_denominators` counts rows with any other unit. Measurement and statistical comparison counts are separate. |
| [registry-sharing.tsv](registry-sharing.tsv) | One row per registry ID across the 8,417 interventional and 2,301 observational records. The plan and available supporting fields come from the IPD sharing module. An empty plan is distinct from NO or UNDECIDED. |
| [registry-references.tsv](registry-references.tsv) | Registry ID and one-based reference position. The reference type, optional PMID and optional registry retraction fields are source values. The citation hash covers the exact supplied UTF-8 string. The registry ID search in the article title or abstract permits spaces, hyphens or a colon before the eight digits. A match alone cannot establish the role of the paper. |
| [registry-publications.tsv](registry-publications.tsv) | One row per PMID, with study counts and bibliographic flags. Europe PMC MED supplied 11,569 records. PubMed supplied 1,431, including the IARC World Cancer Report (PMID 39432694). OA and supplement flags are Europe PMC fields. A blank differs from N. No permission to reuse a supplement follows from the article flag. |
| [registry-notices.tsv](registry-notices.tsv) | Direction follows the cited PMID. ErratumIn points from an article to its correction. ErratumFor points back. The 566 links cover corrections, updates, retractions and expressions of concern. For 403 with another PMID, both directions were verified in PubMed. For the other 163, the source gave a reference without a target PMID. Letters and comments are outside this check. The related_registered field indicates whether the other PMID occurs in this registry screen. |
| [registry-documents.tsv](registry-documents.tsv) | Registry ID and one-based document position. All 88 protocol and analysis-plan files across 57 reviewed studies passed full byte-size and PDF signature checks. The other 978 non-consent files passed a 2,048-byte prefix and total-length check. Checksums cover only bytes fetched. All 274 documents with a consent flag, including bundled documents, are metadata only. |
| [registry-inputs.tsv](registry-inputs.tsv) | Source query, retrieval time, exact response SHA-256 and byte count for 186 ClinicalTrials.gov batches, 259 Europe PMC MED batches and 48 PubMed requests. Reuse and attribution follow the [registry terms](https://clinicaltrials.gov/about-site/terms-conditions), [Europe PMC terms](https://europepmc.org/TermsOfUse) and [NLM policies](https://www.nlm.nih.gov/databases/download.html). |

The 88 downloaded PDFs total 9,572 pages. We ran Poppler text extraction and searched for the exact study identifier after removing whitespace and uppercasing. The matching identifier appeared in 47 files. Some files have no readable text or list sponsor identifiers. A missing text match cannot disprove the registry link. Document checks cover the file and selected pages. They are not a complete review of every analysis. The tables omit document contents and consent data.

Source is the [ClinicalTrials.gov v2 API](https://clinicaltrials.gov/data-api/api) as retrieved on 28 December 2026. The reported data timestamp was 22 December 2026. We applied the study-type filter separately for interventional and observational records and used OR searches of the condition field. Lung terms covered small cell lung cancer, small cell lung carcinoma, SCLC and anatomical wording variants. Colorectal terms covered colorectal, colon and rectal cancers, carcinomas and adenocarcinomas, mCRC and locally advanced rectal disease.

The interventional searches returned 8,358 lung records and 7,598 colorectal records. Their union held 15,433 NCT IDs. We screened condition and title text for explicit lung small-cell or colorectal malignancy mentions after removing common non-small-cell terms. We left infection-related and microbiome studies outside this screen. The resulting 8,417 are text matches. They include basket trials and mixed populations. MSS or pMMR wording does not confirm that every participant was eligible for an MSS-specific analysis. Absence of results in the registry says nothing about publication elsewhere or a reporting obligation.

The observational searches returned 1,450 lung records and 2,316 colorectal records with 3,694 distinct NCT IDs. Of the 2,301 matches, 2,155 mention colorectal disease, 136 mention SCLC and ten mention both. Fourteen mention MSS or pMMR alone and one has mixed MMR wording. There are 1,559 prospective, 493 retrospective, 118 cross-sectional and 108 other records, with perspective missing for 23. The registry reports 560 retaining samples with DNA, 152 retaining samples without DNA and ten retaining none. The field is absent for 1,579. Three observational studies also appear in the focused result screen. They count once in the union.

Registry results were available for 1,164 interventional and 46 observational records. Among 9,420 outcome definitions, 8,898 were marked posted, 502 were marked unposted, and 20 lacked a reporting status. Of those marked posted, 751 had no measurement rows. Use the denominator for the stated group, timepoint and outcome. Distinct outcome, event and participant-flow group IDs have local meanings. Values, missingness and qualifiers should be preserved as submitted.

## Population data

[gwas-review.tsv](gwas-review.tsv) covers 132 studies in 27 publications with summary statistics, selected from the [NHGRI-EBI GWAS Catalog](https://www.ebi.ac.uk/gwas/docs/file-downloads). We checked the v2 study record, the corresponding directory, and the prefix of the original summary file for each study. Where a directory also lists a reformatted or alternate file, the check applies to the selected original. The table distinguishes four rights states.

* `cc0` identifies 98 provider-designated CC0 study files. The original URL, assembly, expected byte length and provider MD5 are supplied. The provider's MD5 is a transfer integrity check.
* `review_ebi_terms` applies to 25 records. Preserve the EBI terms and check study-specific conditions.
* `excluded_for_profit` applies to eight records whose README expressly bars for-profit use.
* `review_study_terms` applies to one study referring to a UK Biobank subset without a confirmed reuse grant in its README.

File URLs are supplied only for the first group. A blank catalog ID means the record remains in the screen. Multiple accessions can map to one catalog entry, including the two COIN series. Never sum association rows as unique participants, independent tests or distinct variants. Keep the original assembly, trait definition, population, effect allele, model and scale with each estimate. External validation requires an overlap check.

[gwas-checks.tsv](gwas-checks.tsv) gives the SHA-256 of the complete original object for all 98 CC0 files. All provider MD5 and byte counts matched. The total of 13,221,743,756 original bytes includes both plain and gzip files. The 483,422,852 data lines exclude one header per file and are counted after decompressing. Four files give intervals. The other 94 files give positions. Sixty COIN files give only chromosome, position and p-value.

[gwas-coordinates.tsv](gwas-coordinates.tsv) reports full-file parsing of the original 98 tables. All 483,422,852 data lines had the expected width, positive positions or ordered intervals and a finite, in-range statistic. Two files give negative log₁₀ p-values. The others give p-values. We found 3,686,828 decreases in start position within chromosome labels across ten files. Range queries must scan the full table or use a verified index. Assembly labels come from the source. No genome conversion, chromosome renaming, allele harmonization or reference sequence check was performed.

## Rechecking this collection

Run `python3 -B tests/test_human_oncology.py` from the repository root. The offline tests check catalog IDs, URL digests, partial byte ranges, citation keys, study relationships, counts and the GWAS file-use boundaries. They make no external requests. If a canonical catalog URL changes, recheck the replacement with the source before refreshing the dated receipt. Adding unrelated catalog records does not change the snapshot totals.
