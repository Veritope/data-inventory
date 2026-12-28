"""Build broad, non-exclusive reading topics from the pinned Genome Gazing navigation titles.

Usage: python conjecture_index.py genome-gazing.html conjectures.tsv new-topics.tsv
"""
import csv
import hashlib
from html.parser import HTMLParser
from pathlib import Path
import re
import sys

CATALOG_SHA256 = "423038b54968526d612469bbdc8d27a690f181e19fe53e27d03c60a74e9a6d89"

# Author-written reading labels for the 16 contextual pages. The ten source maps
# already have a short topic in conjectures.tsv. Title tokens supply all other tags.
CONTEXT = {
    8: "Lamprey chromosome variation",
    14: "T-cell diversity in jerboas",
    38: "Comparative immune biology of hummingbirds",
    52: "Somatic genome variation in cartilaginous fish",
    55: "Expression patterns in gar",
    79: "Antibody diversity in bristlemouth fishes",
    80: "Lamprey immunoglobulin variation",
    111: "Antibody evolution in hippopotamuses",
    156: "Arisong and noncoding RNA",
    207: "Receptor diversity in sharks",
    220: "Comparative primate gene annotation",
    229: "DNA repair in amphibians",
    233: "Human sleep and MRI measurements",
    235: "Comparative DNA replication in mites",
    252: "Immune receptor evolution in mammals",
    273: "Inner-ear gene conservation in mammals",
}
# Broad title tags are retrieval aids. Do not extrapolate biological scope.
THEMES = [
    ("Immune biology", r"antibod|immun|receptor|\b(?:MHC|CD[0-9]+|IgG|[BT][ -]cells?|PD-1)\b"),
    ("Human variation and physiology", r"\bhuman|clinica|patient|sleep|inheritan|parental|father|mother|paternal|maternal|myopath"),
    ("Cell models and tissue", r"\bcell lines?\b|tumou?r|cancer|carcinoma|MC38|cultured cells|tissues?\b"),
    ("Translation", r"codon|translat|reading frame|tRNA|ribosom|amino acid|genetic code|frameshift"),
    ("RNA processing", r"\b(?:tracr|sn[o]?|pi|cr|t|r|m)?RNA(?:s|ses?)?\b|splic|exon|intron|transcript|poly\(A\)|readthrough"),
    ("Chromosome biology", r"telom|chromosom|chromatin|nucleosom|centromer|histone|karyotyp"),
    ("Organelle biology", r"mitochondri|chloroplast|plastid|organelle"),
    ("Comparative genomics", r"mobile|\bDNA|genomes?|gene (?:order|loss|duplication)|repeats?|duplicat|transpos|inversion|insertion|retrocop"),
    ("Protein biology", r"protein|enzyme|peptide|kinase|amino acid|proteom|domain|ubiquitin|methylation|collagen"),
    ("Evolution", r"ancestor|evol|conserved|lost|loss of|lineage|divergen|independently|homolog|\black\b|relatives"),
]
SYSTEMS = [
    ("Human", r"\bhuman|people\b|patients?\b|human-derived"),
    ("Other mammals", r"mouse|mice|primate|monkey|hippo|whale|pango|jerboa|dolphin|mammal|gorilla|chimp|elephant|rodent|marsupial|platypus|cattle|deer|camel|MC38"),
    ("Other vertebrates", r"\bvertebrate|shark|lamprey|frog|toad|fish|hummingbird|turtle|reptile|bird|snake|chicken|zebrafish|amphibian|salamander|\bgar\b"),
    ("Other animals", r"animal|termite|fly\b|flies\b|insect|worm|nematode|mollusc|jellyfish|octopus|squid|aphid|mite|crustacean|beetle|spider|sponge|anemone|coral|starfish|snail|bivalve"),
    ("Plants and algae", r"alga|diatom|plant|grass|\brice\b|millet|sesame|wheat|maize|flower|moss|fern|seed|chloroplast|plastid|tree\b"),
    ("Fungi and protists", r"fung|yeast|mushroom|protist|ciliate|amoeb|slime mold|radiolarian|dinoflagellate"),
    ("Microbial systems", r"phage|virus|viral|archae|bacter|microb|prokaryot"),
]


class Contents(HTMLParser):
    def __init__(self):
        super().__init__()
        self.pages = {}
        self.current = None

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            match = re.fullmatch(r"/genome-gazing/(\d+)", dict(attrs).get("href", ""))
            if match:
                self.current = int(match[1])
                if self.current in self.pages:
                    raise ValueError("Duplicate navigation item")
                self.pages[self.current] = ""

    def handle_data(self, text):
        if self.current is not None:
            self.pages[self.current] += text

    def handle_endtag(self, tag):
        if tag == "a":
            self.current = None


def build(file, review):
    page = Path(file).read_bytes()
    if hashlib.sha256(page).hexdigest() != CATALOG_SHA256:
        raise ValueError("The catalog has changed. Review its version before replacing this screen.")
    parser = Contents()
    parser.feed(page.decode("utf-8"))
    titles = parser.pages
    with Path(review).open(encoding="utf-8", newline="") as f:
        rows = {int(x["conjecture_id"]): x for x in csv.DictReader(f, delimiter="\t")}
    if set(titles) != set(rows) or len(rows) != 270:
        raise ValueError("Page sets differ")
    if set(CONTEXT) != {n for n, r in rows.items() if r["review_scope"] == "context_only"}:
        raise ValueError("Check context topics")
    for n in sorted(titles):
        title = titles[n].strip()
        row = rows[n]
        tags = [label for label, pattern in THEMES if re.search(pattern, title, re.I)]
        systems = [label for label, pattern in SYSTEMS if re.search(pattern, title, re.I)]
        # These four page prefixes were independently read from og:title.
        status = "Experimentally supported" if n in (31,32,33,34) else ""
        if bool(status) != (row["title_check"] == "page_prefix"):
            raise ValueError("Unexpected publisher prefix")
        topic = row["topic"] or CONTEXT.get(n, "")
        yield dict(conjecture_id=n, reading_topic=topic, title_themes=" | ".join(tags),
                   title_systems=" | ".join(systems), publisher_prefix=status,
                   title_sha256=hashlib.sha256(title.encode("utf-8")).hexdigest())


if __name__ == "__main__":
    records = list(build(sys.argv[1], sys.argv[2]))
    with Path(sys.argv[3]).open("x", encoding="utf-8", newline="") as output:
        writer = csv.DictWriter(output, list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
