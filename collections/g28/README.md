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
