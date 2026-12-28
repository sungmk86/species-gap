# NLM MeSH 2026 XML (raw/mesh/20261212) -> table of terms (processed/mesh/mesh2026_terms.tsv)  (2026-12-12)
# One row = one term (descriptor D... or supplementary concept C...)
#   ui, kind (desc/supp), name (the name used in PubMed searches), trees (tree numbers of a desc; C = diseases, D = chemicals and drugs),
#   terms (all names with the same meaning, joined with " | ")
# Run (in the repository root):
#   python3 analysis/app_data/prepare_mesh_terms.py   (standard library only)
import gzip, os, sys
from xml.etree.ElementTree import iterparse
# Data folder: data/ of this repository. To use another folder, set the environment variable SPECIES_GAP_DATA
species_data = os.environ.get("SPECIES_GAP_DATA", "data")
raw = os.path.join(species_data, "raw/mesh/20261212")
out = os.path.join(species_data, "processed/mesh/mesh2026_terms.tsv")
os.makedirs(os.path.dirname(out), exist_ok=True)
n = 0
with open(out, "w") as o:
    o.write("ui\tkind\tname\ttrees\tterms\n")
    for f, tag, kind in [("desc2026.gz", "DescriptorRecord", "desc"), ("supp2026.gz", "SupplementalRecord", "supp")]:
        for ev, el in iterparse(gzip.open(os.path.join(raw, f)), events=("end",)):
            if el.tag != tag: continue
            pre = "Descriptor" if kind == "desc" else "SupplementalRecord"
            ui = el.findtext(pre + "UI"); name = el.findtext(pre + "Name/String")
            trees = ";".join(t.text for t in el.findall("TreeNumberList/TreeNumber"))
            terms = sorted({s.text.strip() for s in el.findall("ConceptList/Concept/TermList/Term/String")})
            o.write("\t".join([ui, kind, name, trees, " | ".join(x.replace("\t", " ") for x in terms)]) + "\n")
            n += 1; el.clear()
print(out, n)
