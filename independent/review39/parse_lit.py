"""Parse downloaded arXiv metadata XML and INSPIRE citation JSON (run with python -I)."""
import json
import xml.etree.ElementTree as ET

base = "D:/Work/science/veneziano-critical-dimension/independent/review39/papers"
tree = ET.parse(f"{base}/arxiv_meta.xml")
ns = {"a": "http://www.w3.org/2005/Atom"}
print("=== ARXIV METADATA ===")
for e in tree.findall("a:entry", ns):
    aid = e.find("a:id", ns).text.split("/abs/")[-1]
    title = " ".join(e.find("a:title", ns).text.split())
    authors = [a.find("a:name", ns).text for a in e.findall("a:author", ns)]
    pub = e.find("a:published", ns).text[:10]
    print(f"{aid} ({pub}) | {title} | {', '.join(authors)}")

print("\n=== INSPIRE CITERS ===")
with open(f"{base}/inspire_citations.json", encoding="utf-8-sig") as f:
    data = json.load(f)
for pid, info in data.items():
    print(f"\n--- Citers of {pid} ({info['citation_count']} total) ---")
    for c in info["recent_citers"]:
        print(f"  {str(c['arxiv']):12s} ({str(c['date'])[:10]}) {c['title']}")
