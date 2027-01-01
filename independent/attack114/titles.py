"""Print titles of arXiv API results. Usage: python -I titles.py file.xml..."""
import re,sys
for f in sys.argv[1:]:
    print('##',f)
    for e in open(f,encoding='utf8').read().split('<entry>')[1:]:
        g=lambda t: re.sub(r'\s+',' ',re.search(rf'<{t}>(.*?)</{t}>',e,re.S).group(1))
        print(g('id')[21:],g('published')[:7],g('title'))
