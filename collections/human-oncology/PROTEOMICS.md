# What can be measured in the proteomics projects?

[Source projects](protein-projects.tsv) · [File coverage](protein-coverage.tsv) · [Matrices](protein-matrices.tsv) · [Reproduction](reproduce/README.md#rebuild-the-protein-panels)

The review followed 17 CC0 projects on [PRIDE](https://www.ebi.ac.uk/pride/). They cover SCLC, colorectal tumors, models and tissue references. Their manifests list 1,443 RAW objects totaling 4,173,599,134,686 bytes. The checks used public design and analysis files. The archive holds the raw spectra.

Eleven projects contributed 31 measurement tables with 212,772 feature rows and 10,778,365 original positions. There are 9,190,347 numeric positions, including 3,422,680 literal zeros. The other 1,588,018 positions are missing or unparseable. Several tables contain the same material at different processing stages. Totals count table positions and include repeat measurements, quality controls and flagged features.

## What do the conjecture labels establish?

The [label search](protein-conjectures.tsv) uses exact case-sensitive membership in semicolon-separated gene fields. [MITD1](https://conjectures.claude.com/genome-gazing/322) occurs on 20 rows across eight projects. These provide independent measurement context. A protein-group label cannot resolve RNA excision, a particular transcript or its protein product. [LINC03112](https://conjectures.claude.com/genome-gazing/25) does not occur as an exact gene label. Some panels lack gene names. This screen cannot test the presence of a specific translation product.

The [measurement counts](protein-detection.tsv) illustrate the difference between a label and a signal.

| Series | MITD1 finding | How to use it |
|---|---|---|
| [PXD029968](https://www.ebi.ac.uk/pride/archive/projects/PXD029968) | Batches 2 and 6 each have 16 numeric entries. Batches 3 and 5 have the label and no values. Batch 4 has no matching label. | Keep absence, missing values and a measured value separate. The repeated batch 6 worksheet adds no independent observations. |
| [PXD031705](https://www.ebi.ac.uk/pride/archive/projects/PXD031705) | One of 340 linked specimen positions is positive. All four source-code groups have median zero with literal zeros retained. | None of the groups passes the ten-positive sensitivity check. A zero can reflect how missing intensities were encoded. |
| [PXD030422](https://www.ebi.ac.uk/pride/archive/projects/PXD030422) | The group includes several protein accessions. There are no finite linked ratios for that row. | The presence of the row cannot supply a response comparison. |
| [PXD055821](https://www.ebi.ac.uk/pride/archive/projects/PXD055821) | The same 60 files have 40 and 48 finite values after initial and final processing, respectively. | Keep processing versions linked and do not transfer phenotypes from the disjoint sample manifest. |

## Which measurements can be grouped?

**Colorectal specimen intensities.** In PXD031705, 340 of 347 specimen columns match file names. The match normalizes a single underscore after the CRC prefix in two keys. The seven unresolved columns stay outside summaries. A second table contains 36 QC runs. The deposited identifiers identify groups of columns. They cannot establish patient-level pairing. The [sensitivity table](protein-lfq.tsv) reports the effect of requiring ten positive values per feature. No imputation or pseudocount is used.

| File code | Linked columns | Features with literal median zero | Features with at least 10 positive values | After removing flagged features |
|---|---:|---:|---:|---:|
| CRC_T | 138 | 9,237 | 6,194 | 6,116 |
| CRC_N | 62 | 9,398 | 5,256 | 5,203 |
| L_T | 126 | 9,423 | 5,940 | 5,878 |
| L_N | 14 | 9,380 | 3,509 | 3,494 |

**Rectal stroma.** In [PXD030422](protein-rectal.tsv), 114 of 122 columns link to one run each. Four have no matched RAW file and four have multiple runs. Three of those link to multiple individuals. The normalized heavy/light ratio uses pooled cell-line material as the heavy reference and tissue as the light sample. A larger ratio needs interpretation in that direction.

The summaries use the median of available linked ratios per individual and then quartiles across labels. Requiring one unambiguous run yields 32 complete response and 29 residual disease labels. Requiring two unambiguous runs yields 32 and 21, respectively. The second requirement concerns the run mapping. For a given protein, one of the two values may still be missing. With a minimum of ten finite label-level observations per group, 2,568 rows have a median in both groups under the first rule and 2,447 under the second. Those counts include flagged rows. These summaries cannot establish treatment effects.

**Colorectal liver metastases.** PXD055821 lists 152 RAW files. Sixty stems in the expression tables match the RAW list. The 92 design-file stems also match the RAW list. Their intersection is empty. The reconstructed panels aggregate all 60 columns and retain both processing stages. Across 9,306 shared protein groups, 46,567 positions are numeric in one version only. See [processing comparisons](protein-reuse.tsv).

**Pooled colorectal tissue.** In [PXD056781](https://www.ebi.ac.uk/pride/archive/projects/PXD056781), three RAW rows per pool map to 13 analysis columns using merged workbook labels. These represent four healthy pools and three each for low-grade adenomas, high-grade adenomas and sessile serrated adenomas. Check the workbook spelling against the annotated sample groups.

**HCT116.** [PXD067308](protein-hct116.tsv) has 56 measurement columns across four protein-group tables. Twenty match after stripping measure suffixes, 15 after restoring the file's MEKi prefix and 21 lack a match. The 35 successful links cover 28 distinct RAW stems. Seven lysate labels recur. The malformed token `0.,0001` occurs 18,955 times and is excluded from numeric results. The query reports the token separately. HCT116 is an MSI comparator.

## Which SCLC annotations need review?

* The [paired cell-line workbooks](protein-panel.tsv) account for 219 RAW files across [pellets](https://www.ebi.ac.uk/pride/archive/projects/PXD029805) and [medium](https://www.ebi.ac.uk/pride/archive/projects/PXD029821). The two panels share 29 labels. Twenty-eight have a Cellosaurus identifier. Design annotations cover 112 DDA files. The remaining 107 DIA files are represented in the workbooks. Four of the seven SCLC-Y labels have a different disease classification in the designs.
* The [H69 table](protein-h69.tsv) has 21 matched columns. Thirteen annotations agree, five conflict and three are controls. Both label sets remain visible.
* The [multiplex study](protein-multiplex.tsv) has 36 reporter positions. Four are marked unavailable in the workbook. The other 32 map to 36 fractions each, giving 1,152 design rows. Four reporters are pooled. The 28 nonpooled reporters include 26 SCLC and two bladder small-cell neuroendocrine labels. Eleven individual labels have both annotated compartments.
* Two [plasma projects](protein-checks.tsv) share 47 individual labels with consistent disease fields and 532 exact majority-protein groups. The checked protein identification tables lack sample-level intensities. Confirm donor overlap before combining the studies.

## Files and counting rules

The [input receipts](protein-inputs.tsv) cover 57 complete files and 12 selected members from five ZIP archives, totaling 2,007,272,310 checked bytes. Sixteen complete files have matching provider SHA-1 values. Each selected member passed ZIP size and CRC checks. SHA-256 covers the file or uncompressed member as indicated. Archive-level digests for range-read ZIPs remain unverified. The [RAW inventory](protein-raw.tsv) stores provider file identifiers, byte counts and hashed lowercase basenames stripped of RAW or mzML extensions. It does not distribute the instrument files.

The [channels](protein-channels.tsv) are zero-based. Each of the 23 source-column panels retains model, pooled-material or QC values. The eight summary panels contain contributor counts, zero counts and quartiles at 25%, 50% and 75%. Quartiles require ten finite observations in the group. This reporting choice reduces exposure to small groups and does not guarantee power. [Summary support](protein-support.tsv) counts rows meeting this rule. Positive-only LFQ sensitivity retains the original feature order and removes literal zeros before applying the same threshold.

A feature can be a protein group, a gene group, a gene or a reported peak. A majority-protein field may contain multiple candidates. Preserve contaminants, reverse hits, site-only flags and the source unit. Do not add overlapping matrix counts or compare intensities across unrelated assays without reviewing normalization. The [reuse checks](protein-reuse.tsv) record comparisons by shared keys. Equality refers to the parsed numeric entries.
