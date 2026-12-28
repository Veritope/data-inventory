# Human cancer driver atlas

**28 December 2026** · [Gene crosswalk](genes.tsv) · [Evidence types](roles.tsv) · [Offline reader](query.py) · [Checksums](SHA256SUMS)

Find the accession, assay and supporting source for a human cancer gene or event. The snapshot links **41 genes** and five additional search keys to **14,956 resources** through **82,901 links**. A resource can be a whole study, an assay-specific subset, a project, a registration or a reference table. Totals across sources overcount independent cohorts.

Of the 256 human CELLxGENE datasets with a processed feature index, 166 have canonical observations. The count checks cover all 166. The other 90 releases contribute only feature evidence.

## Use the reader

Run these commands from this directory with Python 3.10 or later. The reader uses the standard library, makes no network requests and writes results to standard output.

```sh
python3 -B query.py --verify
python3 -B query.py --list
python3 -B query.py TP53 KRAS APC --shared --role paired_adjacent_rna --summary
python3 -B query.py TP53+KRAS+APC --text colorectal --format json
python3 -B query.py BCR::ABL1 --role ordered_rna_fusion
python3 -B query.py CDKN2A+MTAP --role joint_deep_deletion --limit 0
python3 -B query.py NTRK1 --provider PDC-Protein --role primary_ms
python3 -B query.py NTRK3 --role paired_ms
python3 -B query.py APC --role modified_paired
python3 -B query.py KRAS --role star_aliquot_pairs
python3 -B query.py --objects TCGA-COAD --provider GDC --assay rna --limit 2
python3 -B query.py TP53 --role stage_purity_mc3
python3 -B query.py KRAS --role paired_unshared_ms
python3 -B query.py KRAS --layer reference --role location_if_uncertain
python3 -B query.py APC --role immune_study_tpm
python3 -B query.py HER2 --provider ClinicalTrials --layer registry --summary
python3 -B query.py APC --provider GEO --layer lead --limit 10
python3 -B query.py P04637 --scope model --layer all --format csv
python3 -B query.py --check pa/source-rna.json
```

The default returns reported measurements or calls and hides known model-only, mixed-model, xenograft and unclassified studies. A whole study can still include references, cell lines or non-tumor samples. Verify specimen type before using a measurement. Use `--scope all` to include every scope, `--layer all` for all evidence types and `--limit 0` for all matching rows. Repeat a provider, scope, role or layer to select any of several. Filters on different fields apply together. Identifiers are case insensitive. Roles and scopes use their exact spelling.

**Shared accession and joint event answer different questions.** The option `--shared` requires all requested keys at one resource after filtering. A joint event must be looked up by its exact key. `BCR::ABL1` retains partner order. `CDKN2A+MTAP` requires a joint deep-deletion profile. `TP53+KRAS+APC` requires a tested triple intersection. `TEAD-family` and `NTRK-family` retrieve family mentions. Search each named family member for gene-specific measurements. Aliases, HGNC IDs, Ensembl gene IDs, Entrez IDs and mapped UniProt accessions are accepted.

## Read the evidence

| Layer | Unit | Interpretation |
| --- | --- | --- |
| reported | Gene or event × resource × role | A reported call, numerical measurement or eligible comparison was found. Roles specify which. |
| axis | Gene × release | A feature column, gene index or less certain protein mapping was located. |
| reference | Gene or event × source | A curated assertion, protein record, structural mapping, target-level assay index or published driver call. |
| registry | Marker × registration | A result label or numeric field contains the marker. Check detection method, group, time frame and endpoint. |
| lead | Marker × study or registration | A title or description points to a possible source. Confirm the underlying assay and identity. |

Resolve `evidence.tsv` through `resources.tsv` on `resource` and [the 96 role definitions](roles.tsv) on `role`. The summary counts unique resources within each marker, role, provider and scope. Pipe-separated `catalog_ids` point into [the catalog](../../index.json). A blank ID means no matching catalog entry was assigned. The inventory is a dated search across selected release families. Missing links can reflect query limits, unpublished results, unavailable tissue, assay coverage or unresolved identifiers. Short labels such as APC, AR and KIT can have unrelated meanings.

## Measurement boundaries

**CPTAC and other release families overlap.** The local CPTAC keys are project, site, GDC disease type and specimen-role strata. The denominator for a link depends on the assay. Compare individual primary specimens only when the case and sample labels agree. A case with several same-role files or an assay with several possible specimen labels is excluded. The public GDC input manifests cover all open bulk STAR, masked somatic exome and AscatNGS gene files in the named projects, including files excluded from the analysis. The index omits participant labels. Use the official source metadata for new joins.


- **cBioPortal and GDC.** cBioPortal single-gene links require positive counts and aligned panel counts. Joint links require positive filtered profiles and consistency checks. Second-partner filters cover ALK, ROS1, RET, NTRK1, NTRK2 and NTRK3. A positive structural record does not prove an expressed fusion. A GDC occurrence can recur in a case. Controlled files are outside the reader.
- **PanCan and Gao.** TCGA RNA uses a single quality-checked primary record per eligible case. Solid normal comparisons use the same case and platform. MC3 groups use mapped, passing coding or splice calls and a separate no-row group. The [Pan-Cancer Atlas](https://gdc.cancer.gov/about-data/publications/pancanatlas), [RNA fusion supplement](https://doi.org/10.1016/j.celrep.2018.03.050), GDC, HPA, IntOGen and cBioPortal can reuse TCGA.
- **Specimen mix.** Stage groups use only the explicit AJCC pathologic stage field in TCGA-CDR, grouped into I or II and III or IV. Cases with other or unresolved labels do not enter either comparison. The purity restriction uses a called ABSOLUTE solution from the same vial. These restrictions change the set of cases.
- **TCGA processing sensitivity.** The STAR comparison reuses 656 of 658 original tumor and solid normal pairs, with the same two aliquots per case. One pair in CHOL and one in STAD lack a unique match for both members. The GDC object index covers all 1,312 included files. The link requires at least ten pairs in a cancer type. These are repeated measurements of the original material.
- **TCGA copy measurements.** The segment roles use a single segment covering all protein-coding transcript spans of the gene in [GENCODE v19](https://www.gencodegenes.org/human/release_19.html) on hg19. QC, clinical inclusion, called ABSOLUTE arrays and exact vial labels restrict the joins. The ABSOLUTE deletion flag and zero total modal copies can disagree. Joint losses require coherent zero allele and total modes and the deletion flag at both loci. Positive-copy loss of heterozygosity and a coding call can occur in the same sample without showing which allele carries the call. The SNP 6.0 array and the ABSOLUTE estimates share input material.
- **CPTAC.** Somatic groups require a nonempty public masked file, unflagged coding or splice records and concordant gene identifiers. No row remains a distinct observation. Absolute copy estimates include minimum and maximum bounds. A joint complete-range zero requires all three values to be zero for each gene. Four-modality links require RNA and protein values, a numerical copy estimate and an eligible masked file on the same specimen. The masked file may have no call for that gene.
- **PDC.** The provider `PDC` reports study-wide spectral counts. `PDC-Protein` restricts quantitative assemblies to explicitly typed tissue specimens with unique sample and case-role matches. It uses reported log ratios or normalized DIA intensities. Named numerator and denominator channels must have the same reference for paired comparisons. Whole-study and subset entries refer to the same PDC accession. Clinical material may occur in multiple experiments. The PDC overlap hint groups releases linked by identical paired case and sample labels or matching case labels in the same program. It uses the smallest accession in the group. Check all source materials again for unrecognized reuse.
- **Peptide scope.** The paired unshared role requires four values on each pair. Both tumor and normal specimens must have a reported all-peptide and unshared-peptide log ratio, with matching channel references. A larger all-peptide study can fail this restriction.
- **Modified proteins.** The provider `PDC-Modification` indicates a human gene assignment with at least one quantified row in ten primary tumors or ten matching tumor and solid normal pairs. Each pair must have a compatible reference. Each qualifying row must meet the threshold on its own. Modification abundance can depend on total protein, sample mix and measurement coverage. These links cannot establish occupancy, function or independent replication. The overlap hint lists known total-protein groups with matching case and sample labels when available. Additional overlap among modification studies is possible.
- **CELLxGENE.** Feature presence comes from the processed H5AD gene index. Detection uses the raw count layer when present, otherwise the count matrix, with a verified Ensembl match. Use nonempty canonical records, in-tissue where provided, with tissue sample type and an oncology-related disease label. That label can include nonmalignant disease and normal cells in a cancer sample. Canonical records (`is_primary_data`) indicate dataset provenance. Positive counts exclude explicitly stored sparse zeros. Within-dataset checks reconcile tissue counts and label coverage across two reads. Cells, nuclei, spots and beads are different units from patients. References are the [CZ CELLxGENE Discover collections](https://cellxgene.cziscience.com/collections) and linked publications.
- **Human Protein Atlas.** [HPA v26](https://www.proteinatlas.org/about/download) group tables and gene annotations are credited under [CC BY 4.0](https://www.proteinatlas.org/about/licence), subject to source-specific third-party terms. Selected [location annotations](https://doi.org/10.1126/science.aal3321) preserve uncertainty. Separate immune cell references are drawn from HPA, [Monaco et al.](https://doi.org/10.1016/j.celrep.2019.01.041) and [Schmiedel et al.](https://doi.org/10.1016/j.cell.2018.10.022). A published cell label can cover different underlying populations across studies.
- **Tissue and model references.** GTEx medians were checked against public v10 expression matrices. GTEx and HPA include overlapping reference sources. Compare like units and strata only. Group related lines when comparing DepMap, CCLE or ProCan. See [DepMap 24Q4](https://doi.org/10.25452/figshare.plus.27993248.v1), [CCLE](https://doi.org/10.1016/j.cell.2019.12.023) and [ProCan](https://doi.org/10.6084/m9.figshare.19345397.v1).
- **Clinical and literature leads.** ClinicalTrials.gov records are provided by sponsors and investigators. Titles, study arms, baseline categories and reported outcomes have distinct roles. A denominator is checked only for the explicit denominator role. Inspect the registration and any amendments. GEO, ArrayExpress, Expression Atlas and PRIDE references can overlap.
- **Structural and curated sources.** HGNC, reviewed UniProt proteins and PDBe mappings anchor identity. ClinVar, ClinGen, CIViC and IntOGen require source review. The ChEMBL 37 index filters for positive, exact, nM binding records with duplicate and validity flags cleared. The direct human roles also require a matching source document, relationship D, confidence score 9 and human assay taxon 9606. The several-document roles require the same compound identifier, endpoint and assay format across two or more documents after removing linked variant records. Missing variant links leave the construct uncertain. Multiple documents can reuse measurements. A human target ID alone cannot establish a human assay, construct, selectivity, efficacy or calibrated affinity model.

## Locate files

[The file index](objects.tsv) names public objects, their accession, assay, byte size and verification level. Select a source using the gene lookup, then inspect its whole file manifest. A file belongs to a release. Its presence does not establish that it contains a measurement for a particular marker. The explicit file scopes can include references or mixed material.

```sh
python3 -B query.py --objects PanCan --provider GDC
python3 -B query.py --objects CPTAC-3 --assay cn --limit 0 --format csv
python3 -B query.py --objects PDC000771 --assay dia --scope all
python3 -B query.py --objects all --provider CELLxGENE --format csv --limit 0
python3 -B query.py --verify-file pa/source-rna.json ./local-rna-matrix.tsv
```

The verifier accepts a file ID or receipt and a local file. Use the original provider bytes without changing compression or line endings. The `file` level compares the entire file against the retrieval SHA-256. The `ranges` level checks only the recorded byte spans and total file length. The `listing` level uses provider size and MD5 and does not claim an independent download. MD5 is a compatibility check supplied by the source. Use the provider landing page and stable file ID to locate PDC downloads. Temporary links are never stored. Apply the source terms before obtaining any data.

## Recheck sources

Each resource has a `record_check`. The evidence column `checks` lists supporting keys separated by pipes. Look up either in `checks.tsv` or use `--check`. The ledger records retrieval time in UTC, byte count, SHA-256 and a public locator. Search cursors and temporary signed downloads are omitted. The online version may have changed.

| Mode | Meaning of the digest |
| --- | --- |
| get, projection, git | Bytes received after HTTP transport decompression, or the retrieved repository file. A projection retains only selected fields locally. |
| post | Response bytes. The exact JSON query and its separate digest are in `post-bodies.tsv`. |
| assembled | Complete file reassembled from ranges and checked against the provider digest. |
| ranges | SHA-256 of compact JSON arrays of ordered inclusive start, end and range SHA-256 values. See `byte-ranges.tsv`. Repeated reads count toward the transferred bytes. |
| gdc_object | Full open GDC object bytes matched to the workflow manifest, size and provider MD5. |
| pdc_object | File bytes matched to PDC size and MD5. The source key contains the study and file UUID. The URL is the stable public manifest for locating that file. |

The offline verifier checks the release digests, request hashes, range ledgers, joins and reference integrity. It does not refetch provider data. This directory contains metadata and source references. Consult underlying records for measurements and attribution. Access, reuse and redistribution vary by file. An open link confers no automatic commercial rights. Credit the TCGA Research Network, CPTAC, NIH Genomic and Proteomic Data Commons, GTEx Consortium, [Human Protein Atlas](https://www.proteinatlas.org/), HGNC, CZ CELLxGENE contributors and applicable original studies. ChEMBL-derived metadata is attributed to [EMBL-EBI ChEMBL](https://www.ebi.ac.uk/chembl/) under [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/). Apply the provider terms to reused content. No participant-level profiles are redistributed. Use this inventory for research only.
