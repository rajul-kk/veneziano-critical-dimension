"""Parse extra arXiv metadata and citers of 2212.13998 to UTF-8 text (run with python -I)."""
import json
import xml.etree.ElementTree as ET

base = "D:/Work/science/veneziano-critical-dimension/independent/review39/papers"
lines = []
with open(f"{base}/inspire_citations.json", encoding="utf-8-sig") as f:
    data = json.load(f)
info = data["2212.13998"]
lines.append(f"=== Citers of 2212.13998 ({info['citation_count']} total) ===")
for c in info["recent_citers"]:
    lines.append(f"  {str(c['arxiv']):12s} ({str(c['date'])[:10]}) {c['title']}")

lines.append("\n=== EXTRA ARXIV ABSTRACTS ===")
tree = ET.parse(f"{base}/arxiv_extra_meta.xml")
ns = {"a": "http://www.w3.org/2005/Atom"}
for e in tree.findall("a:entry", ns):
    aid = e.find("a:id", ns).text.split("/abs/")[-1]
    title = " ".join(e.find("a:title", ns).text.split())
    authors = [a.find("a:name", ns).text for a in e.findall("a:author", ns)]
    pub = e.find("a:published", ns).text[:10]
    summ = " ".join(e.find("a:summary", ns).text.split())
    lines.append(f"\n[{aid}] ({pub}) {title}")
    lines.append(f"  Authors: {', '.join(authors)}")
    lines.append(f"  Abstract: {summ}")

with open(f"{base}/extra_abstracts.txt", "w", encoding="utf-8") as out:
    out.write("\n".join(lines) + "\n")
print("Wrote extra_abstracts.txt, lines:", len(lines))
