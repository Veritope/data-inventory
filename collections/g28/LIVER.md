# Sample identity in five human cell-line proteome deposits

[400 acquisition files](liver-files.tsv) · [Five study sheets and their SHA-256 values](liver-sheets.tsv) · [Cellosaurus checks](liver-registry.tsv) · [Verifier](line_crosswalk.py)

**Do not assign PXD036643 samples by the Cellosaurus column alone.** The community sheet contains 99 unique rows for 162 RAW files. All 99 have a matching filename, fraction and replicate, yet 40 carry a Cellosaurus accession inconsistent with the printed cell-line name. Another 63 have no sheet row. This is a metadata conflict. Identifying which physical stock went into any vial requires independent evidence.

| PXD036643 name | Files | Sheet rows | As supplied | Registry match for the name | What the supplied code denotes |
|---|---:|---:|---|---|---|
| MHCC97H | 18 | 9 | CVCL_4973 | CVCL_4972 | MHCC97-L |
| MHCC97L | 18 | 8 | CVCL_4972 | CVCL_4973 | MHCC97-H |
| HCCLM6 | 18 | 11 | CVCL_4979 | CVCL_7680 | TM-28, a mouse line |
| HepG2.2.15 | 18 | 12 | CVCL_1648 | CVCL_L855 | RCM-1, a human rectal cancer line |

The four other sheets have a row for every acquisition and agree with the name lookup. They cover PXD000529 (96 files), PXD000533 (96), PXD002453 (30) and PXD032201 (16). All four label MHCC97-H with CVCL_4972. The printed MHCC97H group in PXD036643 has no entry with both an accession and a concordant name. A selection using only CVCL_4972 in that study would retrieve eight files labeled MHCC97L.

## How to read the tables

* The unit is one native acquisition. A WIFF pair contributes its WIFF file once. Fetch the associated .wiff.scan companion for instrument processing. Derived result files, peak lists and alternate formats do not create new samples.
* The source sheet supplies the original name, accession, replicate and fraction whenever present. A missing row keeps its metadata cells empty and uses the native file prefix for the label. The name lookup is an interpretation in its own column. The status is agreement, conflict or no_sheet_row. Agreement alone does not authenticate a cell line.
* The PRIDE ID is an archive identifier. Only the sha1_source column reports an upstream digest. Byte counts refer to the PRIDE API listing at review. Check actual transfer length and digest before using spectra.
* PXD000529 and PXD000533 share a publication. MHCC97-H and MHCC97-L derive from MHCC97. HCCLM3 derives from MHCC97-H and HCCLM6 from HCCLM3. Repeated stocks, fractions, injections and descendants cannot establish population recurrence. Tumor proteome spectra alone do not establish cell-surface presentation.

## Reproduction and sources

Run `python3 -B line_crosswalk.py` from this directory with Python 3.10 or newer. The offline checks validate counts, filenames, status, identifiers and internal joins. Add `--online` to compare every line against the exact PRIDE sample sheets, project file pages and Cellosaurus endpoint values. An upstream edit or unavailable service can fail that check. Review changes before replacing the snapshot. No vendor files are downloaded by the verifier.

Reviewed 28 December 2026. Each study ID links to its catalog record via liver-sheets.tsv. Respect the project-specific access and reuse terms. This collection contains metadata and source checks only. Cell-line name and taxon checks use [Cellosaurus](https://www.cellosaurus.org/) from the SIB Swiss Institute of Bioinformatics, [Bairoch 2018](https://doi.org/10.7171/jbt.18-2902-002), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Column joins, alias interpretation and conflict labels are derived here. The unrelated registry entries in the table document incorrect references in the human sample metadata.

[CHPP liver models](https://doi.org/10.1021/pr400902u) · [PXD002453](https://pubmed.ncbi.nlm.nih.gov/26202631/) · [PXD032201](https://pubmed.ncbi.nlm.nih.gov/35720116/) · [PXD036643](https://doi.org/10.1038/s41597-022-01845-x)
