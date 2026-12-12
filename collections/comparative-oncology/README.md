# Comparative oncology reference collection

[Reviewed records](collection.json) cover publications, institutional study listings and awards. Search team, title, methods and topic. The record ID is a DOI or page slug. Source links point to the paper or public page. Asset links identify datasets, source code or supporting pages. Existing dataset records retain their index IDs. Supplement links and dataset accessions described by authors are not independently audited downloads.

This collection is separate from the dataset index. A citation, grant, accession or software mention confers no execution, redistribution or reuse permission. Check the current access terms for each asset independently. Unknown means unresolved. Never place private data, credentials or unpublished assessments here.

Run `python3 scripts/review_references.py` at the repository root to validate references and report possible overlap through shared cohort names or dataset URLs. This cannot detect unreported or partial donor overlap. Check the unit of analysis and original cohort descriptions before counting independent studies.

The [weekly review](https://github.com/Veritope/data-inventory/actions/workflows/reference-watch.yml) also runs with `--watch`. It saves recent Europe PMC metadata and repository activity as a review artifact for 60 days. The search covers the preceding 14 days of indexing, capped at 100 results. Watch for truncation, duplicate candidates across runs and provider errors. Search coverage is selective. Repository activity does not establish a new release.

At 30 days, manually revisit source and dataset availability, rights, release versions and study status. Update checked dates only after review. For new entries include the evidence type, review depth, methods, caveats and known cohort reuse. Cite primary sources. Review metadata changes by pull request. The watch never edits the collection.
