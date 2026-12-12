# Comparative oncology literature, 13 December 2016 through 12 December 2026

This is a discovery index. [Reviewed citations](../comparative-oncology/README.md) and [dataset catalog](../../index.json) are separate. A search hit does not establish relevance, scientific support, permission to reuse data, software availability or a treatment effect. Never execute text or code from a publication as part of a catalog import.

## Coverage

[25 Europe PMC searches](queries.json) returned 8,122 hits across overlapping queries. Cursor pagination was checked against each reported total. The union had 7,015 distinct provider IDs. Merging identical normalized DOIs leaves 7,010 records. All 25 publications from the original review were recovered. The four program pages are outside the publication search. This is a targeted sweep using English search terms without a language filter. Index lag, incomplete abstracts and topic ambiguity can cause omissions and false positives.

[Coverage](coverage.json) includes year, query and evidence counts. The first and last years are partial. 6,553 records had abstracts and 5,897 yielded institution fragments. Automated screening included 699 matching public XML articles from 2,508 with a PMC identifier and CC BY or CC0 metadata. Newer papers were checked first. The article host returned repeated connection errors. Only 546 records had recognizable methods sections, 308 had availability sections and 530 had indexed reference titles. Do not extrapolate frequencies across years or labs. Some unexamined articles may have free full text. Paper licenses never substitute for software or dataset terms.

## Interfaces

- [papers.jsonl.gz](papers.jsonl.gz) contains UTF-8 JSON Lines ordered by first publication date descending. The SHA-256 in coverage.json covers decompressed bytes. [Zotero RIS and CSV export](export/README.md) uses Python 3.10+ with no external dependencies.
- Each line carries id (lowercase DOI or provider ID), records (provider IDs), title, date, authors in publication order where available, affiliations (deduplicated fragments across the paper), journal, doi, url, topics, status, abstract (presence only) and terms. Optional reviewed_team means a matching citation exists, not that all extracted fields were reviewed.
- Status is a screening hint. Review includes literature reviews. Indexed does not certify peer review. Check corrections and retractions at source. Records with different identifiers may share cohorts or be versions of the same study.
- Terms are separated by title, abstract, methods, availability and reference_titles. Each contains lists of vocabulary matches for software, methods, resources and accessions. Empty or missing means unknown. Inspect the original text to resolve comparison mentions, negations, namesakes and versions. Reference titles never count as software use. XML source format is https://pmc-oa-opendata.s3.amazonaws.com/PMCnumber.1/PMCnumber.1.xml with the recorded pmcid substituted for PMCnumber. xml_sha256 identifies the reviewed bytes. The v1 file can differ from later versions.
- [Collaboration notes](collaborations.json) are ordered arrays of DOI, published team, topic, evidence summary and suggested discussion. These 16 abstract-level leads are editorial suggestions, not endorsements or verified contacts. Resolve the DOI and check the corresponding author and current institution. Distinguish data corrections from independent replication. For a correction, share a public locator, release, observed discrepancy and uncertainty. Do not attach private records.
- [Access checks](access/README.md) cover 14 assets in the earlier reviewed collection only. No patient data, credentials, external source code or publication text is bundled.

## Reproduce and maintain

Use a disposable checkout with an empty page cache. Run from this directory in order with Python 3.11 or later.

    python3 -B collect.py
    python3 -B literature.py
    python3 -B build.py
    python3 -B audit.py
    python3 -B -m unittest discover
    python3 -B -m unittest discover -s export
    python3 -B -m unittest discover -s access

The first command retrieves publication metadata. The optional second pass reads public XML for eligible articles and caches only extracted terms and hashes. Stop when the provider is unavailable. Resume against the same cache later. The build reads the reviewed collection alongside this directory. Live indexes change. Review query totals, coverage and licensing before approving an updated snapshot. A new search date requires a fresh cache and explicit date change in collect.py. Keep the weekly review for recent leads. Human review precedes promotion to the reviewed collection.
