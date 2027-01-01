"""Print keyword excerpts of a saved arXiv html page. Usage: read_paper.py FILE START END KEYWORD ..."""
import html, re, sys
sys.stdout.reconfigure(encoding='utf8')
t = open(sys.argv[1], encoding='utf8', errors='ignore').read()
t = re.sub(r'(?s)<(script|style|annotation)[^>]*>.*?</\1>', '', t); t = re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', ' ', t)))
print(t[int(sys.argv[2]):int(sys.argv[3])])
for k in sys.argv[4:]:
    hits = list(re.finditer(k, t)); print('\n##', k, len(hits))
    for m in hits[:3]: print('  -', t[max(0, m.start()-200):m.start()+300])
