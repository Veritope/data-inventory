# Public metadata checks for the reviewed comparison links

On December 12, 2026 the [report](checked.json) matched all 10 dataset and four software identifiers in the [reviewed collection](../../comparative-oncology/collection.json) to public provider records. One ENA request timed out and succeeded on retry. The checker reads metadata only. It does not test downloads, install packages, verify methods, contact authors, or grant permission to reuse data.

| Metadata provider | Matched | Explicit license identifier obtained |
| --- | ---: | --- |
| NCBI GEO via Entrez GDS summary | 7 | None returned by this check |
| ENA project metadata for BioProject | 1 | None returned by this check |
| BioStudies | 1 | None returned by this check |
| DataCite for Zenodo | 1 | CC-BY-4.0 for record 19071268 |
| GitHub repository metadata | 4 | MIT for DanHolbrook/LeishDog_Atlas only |

Twelve records need an independent rights review before reuse. An unknown license field means this check did not establish the rights. GitHub license detection is a hint. Verify the exact revision and terms. The Zenodo license applies to the deposited dataset and does not establish licensing for the associated software.

For comparisons, GSE229457 lists both dog and human material while GSE229458 lists dog material. GSE153647 lists mouse material even though its title mentions humans. A publication associated with a dataset need not be its original source. Linked PMIDs are provider metadata, not proof of independent samples.

From this directory run `python3 -B -m unittest discover -s .` offline. Run `python3 -B verify.py > candidate.json` for an online refresh and review differences before updating the checked report. A nonzero exit indicates an unresolved metadata request, identifier mismatch, empty inventory, or a license field change requiring review.
