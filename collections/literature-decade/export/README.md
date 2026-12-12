# Export the bibliography

From this directory, run with Python 3.10+ and no external packages.

```sh
python3 export_refs.py --input ../papers.jsonl.gz --term comparative --output review.ris
python3 export_refs.py --input ../papers.jsonl.gz --term comparative --term 2025 --output review.csv
python3 -B -m unittest discover -v
```

Omit `--term` for the full snapshot. Each term must appear in at least one exported field, ignoring case. Searches use ID, title, ISO date, author names, journal, DOI, URL, topics and status. Author and topic arrays appear as separate RIS tags or pipe-separated CSV text. The input is gzipped UTF-8 JSON Lines. A completed export replaces an existing output, including when there are no matches.

In Zotero choose **File → Import → A file** and select the RIS file. Check author parsing and publication types after import. RIS uses journal article when a journal is present and generic otherwise. The record ID and screening status are also saved in a note. An indexed article or preprint still requires review.

CSV output quotes all cells and prefixes possible spreadsheet formulas with an apostrophe. Both formats flatten line breaks and control characters. Use the original snapshot for exact source text.

## Offline directory

From this folder run `python3 directory.py /tmp/Veritope-directory.html`.
Open the generated file in a browser with JavaScript enabled. The template in
this folder lacks the embedded records. The generated copy verifies the input
checksum at build time, needs no server and loads no remote resources.
Only publication links leave the directory when you open them.

Use **Collaboration notes** for editorial leads or **Previously reviewed** for
the earlier bibliography. Search by author, organization or DOI in the default
view. Selecting an evidence location limits the search to extracted terms in
that section. **Cited titles only** searches references, which cannot establish
use by the citing authors. Confirm use, version and permissions at the source.
