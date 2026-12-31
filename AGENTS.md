# Using this inventory from an agent or pipeline

This repository is Veritope's live, machine-consumable catalog of public oncology, immunology, structural, and single-cell datasets serving both active human Eradication Programs (**`EP-001-HUMAN-SCLC`** and **`EP-003-HUMAN-MSS-CRC`**; **`EP-002-DOG-MCT`** archived/comparative) and shared Research Objectives (`G1`–`G32+`).

## The one file to load
[`index.json`](index.json) — a flat list of every catalogued dataset with normalized, derived fields. Everything else (`index.csv`, `stats.json`, `by-category.md`, `by-program.md`, `README.md` snapshot) is generated from `catalog/*.yaml`.

Each record carries, in addition to the curated fields:
- `open_access` (bool)
- `agent_automatable` (bool) — open **and** has a programmatic endpoint
- `ingest_endpoint` — preferred URL (`api` → `download_url` → `landing_url`)
- `commercial_use` (`True` = permissive, `False` = restricted/NC, `None` = unknown/verify)
- `feeds_stages` — research-agenda stages (0–5) the dataset supports

## Typical queries
```python
import json
data = json.load(open("index.json"))

# Everything an agent can pull today with no human in the loop:
ready = [d for d in data if d["agent_automatable"]]

# Active human Eradication Programs (EP-001-HUMAN-SCLC & EP-003-HUMAN-MSS-CRC):
sclc = [d for d in data if "human" in d["species"] and "sclc" in (d["id"] + " " + d["description"]).lower()]
crc = [d for d in data if "human" in d["species"] and any(k in (d["id"] + " " + d["description"]).lower() for k in ("crc", "colorectal"))]

# Canine (EP-002-DOG-MCT archived / comparative) data:
dog = [d for d in data if "dog" in d["species"]]

# Commercial-safe only (Veritope is for-profit) — skip unknown/restricted:
commercial_ok = [d for d in data if d["commercial_use"] is True]

# Controlled-access cohorts (DUA/dbGaP/EGA required — do not scrape around):
controlled = [d for d in data if d["access"] == "controlled-access"]
```

## Before ingesting any dataset
1. **Check `license` and `caveats`.** Some sources forbid commercial training or redistribution (e.g., `CC BY-NC-ND 4.0`). Honor it.
2. **Check `access`.** `controlled-access` requires DUA/dbGaP/EGA approval first; never scrape around it.
3. **Respect `agent_access`.** Prefer bulk/API endpoints over scraping and honor rate limits.
4. **Record provenance.** Keep the `id`, source URL, accession/DOI/PMID, and pull date so results remain reproducible and citable.

## Catalog public datasets as you find them

**Push each missing public dataset record as soon as you verify it.** Every research worker owns this step. This applies during discovery, analysis and review, including useful supplements and sources that yield negative results. A research submission does not update the inventory. When one coordinator handles publication, send verified metadata immediately and confirm the resulting commit together.

1. **Check for reuse.** Fetch `origin/main` in a clean checkout of this repository before editing. Search its `index.json` for accessions, DOI or PMID, titles, aliases and file URLs. Reuse the existing ID for the same material. For distinct assays, tables or cohorts from the same study, cite the related IDs and document any overlap or uncertainty.
2. **Verify the source.** Check the landing page, identifier and a file or API response where available. A challenge page can return HTTP 200. Check the species, sample counts, units, access terms and file-specific rights. Use `unknown` when permission to reuse the data is unclear. Article and dataset licenses can differ. Respect controlled access and blinded holds.
3. **Publish public metadata only.** Keep participant identifiers, raw files, private results, credentials and signed URLs out of the repository. Append the verified entry to the matching `catalog/<category>.yaml`. Follow the [schema](SCHEMA.md). Verified catalog additions go directly to `main` without a pull request. Code and policy changes follow the review process.

```yaml
- id: my-cohort-slug
  name: Short Human-Readable Cohort Title (Author Year / Repository)
  category: cancer-genomics        # see SCHEMA.md for the 12 categories
  species:
  - human                          # human | dog | mouse | ...
  description: 'What is in the cohort, sample counts, and biological scope.'
  scale: 'N patients / samples'
  modalities: [bulk-rna-seq, mutation-calls, clinical]
  formats: [tsv, api]
  landing_url: https://...
  download_url: https://...
  api: https://...                 # optional; sets agent_automatable=true with open access
  license: unknown                 # exact SPDX/license string, or 'unknown' if unverified
  access: open                     # open | registration | controlled-access | request | unreleased
  provenance:
    maintainer: Lab or Repository
    key_refs: ['10.xxxx/...', 'PMID:12345678']
  relevance:
    programs: [presentation, design]  # presentation | recognition | design | comparative
    why: 'Why this cohort matters for active human programs (EP-001-HUMAN-SCLC, EP-003-HUMAN-MSS-CRC), G1-G32+, or archived/comparative EP-002-DOG-MCT.'
  agent_access: 'How an automated agent fetches it (auth, endpoint, format).'
  caveats: 'License limits, cohort overlaps (for N_eff deduplication), or compartment caveats.'
```

### Publish and verify the record

Start with a clean checkout based on the current `origin/main`. Replace the example ID and category file below. Two common YAML errors can block the entire build.

- Quote text containing a colon followed by a space, including continuation lines. For example, use `description: 'Biopsies: 100 limited-stage and 261 extensive-stage samples.'`
- When appending machine-generated YAML, write repeated lists in full. An anchor such as `&id001` and its alias `*id001` may already appear in the category file. Two snippets can each parse successfully and fail when combined. Expand aliases in the new entries and leave existing entries intact.

**Build and check the proposed change.** Keep each verified record and its generated files together. The build checks the schema. A successful build can still include older copies of other workers’ records. The [publication check](scripts/check_catalog_publish.py) compares all staged IDs and fields with the fetched main branch and rebuilds the six outputs in a temporary directory. It reports unexpected edits by ID.

For one new record, use the following Bash commands after editing the category file. Keep the same shell for the verification step.

```bash
catalog_files=(catalog/cancer-genomics.yaml)
catalog_changes=(--add my-cohort-slug)

git fetch origin main &&
python3 scripts/build_index.py &&
git add -- "${catalog_files[@]}" index.json index.csv stats.json by-category.md by-program.md README.md &&
git -c core.whitespace=cr-at-eol diff --cached --check &&
python3 scripts/check_catalog_publish.py "${catalog_changes[@]}" &&
git diff --cached --stat &&
git diff --cached -- "${catalog_files[@]}"
```

For a batch, list each changed file in `catalog_files` and every new ID after `--add`. For example, use `catalog_changes=(--add first-id second-id)`. A verified correction to an existing record uses `--amend existing-id` and can be combined with additions. Only name corrections you intended and verified. If you see unexpected changes, inspect the listed IDs and recover the latest source records before retrying. Never add an unexpected ID to the list just to pass the check.

After the checks pass, review the diff and replace the sample commit message. If you change the files, rebuild and check again. Push only the verified metadata and generated files.

```bash
git commit -m "Add verified dataset my-cohort-slug" &&
git push origin HEAD:main &&
git fetch origin main &&
python3 scripts/check_catalog_publish.py --published "${catalog_changes[@]}"
```

The last command checks that the commit is on the fetched branch and that every declared record still matches all its submitted fields. Another update may have changed a record even if the original commit remains in the history. Keep the publication pending until you can verify the current remote copy.


If another worker pushed first, refresh from `origin/main`, check again for duplicates and reapply only missing YAML entries in a clean checkout. Regenerate the indexes and retry. Never force-push or overwrite another worker’s generated files.

Record the dataset ID and verified commit at handoff. If a source already exists, cite its ID. If verification or write access fails, record the source, blocker and remaining step. A local edit or an unverified push remains pending.

See [comparative oncology references](collections/comparative-oncology/README.md) and [the ten-year bibliography](collections/literature-decade/README.md) for curated literature collections (keep discovery searches separate from reviewed imports).

The [human oncology evidence review](collections/human-oncology/README.md) includes source checks, study overlap and conjecture links. Use its [data dictionary](collections/human-oncology/TABLES.md) for units, rights and review scope. Run `python3 -B tests/test_human_oncology.py` after changing a referenced URL or accession.

## Cancer driver coverage

Use the [driver atlas](collections/cancer-drivers/README.md) for gene and event lookups
across cancer types. Run `python3 -B tests/test_cancer_drivers.py` when changing a
linked accession or evidence category. Treat identifiers as links between resources.
Check the source terms and cohort overlap before combining measurements.
