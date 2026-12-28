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

## Adding verified cohorts on the fly (commit directly to `main`)

Do **not** open a PR just to add verified public cohorts to `catalog/*.yaml`. Once you have verified the live URL, accession/DOI/PMID, and conservative `license` (mark `unknown` whenever dataset redistribution terms are unverified — never guess permissive licensing), append the entry to the matching `catalog/<category>.yaml` (see [`SCHEMA.md`](SCHEMA.md) for all vocabularies):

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

Then validate, rebuild, and push directly to `main`:
```bash
git pull origin main
python3 scripts/build_index.py    # must exit 0; validates schema & regenerates all indexes
git add catalog/ index.json index.csv stats.json by-category.md by-program.md README.md
git commit -m "Add verified cohort: <id>"
git push origin main
```

See [comparative oncology references](collections/comparative-oncology/README.md) and [the ten-year bibliography](collections/literature-decade/README.md) for curated literature collections (keep discovery searches separate from reviewed imports).

The [human oncology evidence review](collections/human-oncology/README.md) includes source checks, study overlap and conjecture links. Use its [data dictionary](collections/human-oncology/TABLES.md) for units, rights and review scope. Run `python3 -B tests/test_human_oncology.py` after changing a referenced URL or accession.

## Cancer driver coverage

Use the [driver atlas](collections/cancer-drivers/README.md) for gene and event lookups
across cancer types. Run `python3 -B tests/test_cancer_drivers.py` when changing a
linked accession or evidence category. Treat identifiers as links between resources.
Check the source terms and cohort overlap before combining measurements.
