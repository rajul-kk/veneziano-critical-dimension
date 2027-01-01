"""Im A/S^2 and its level pairs above S = 12.5: attack66/disc.py with a larger contour. Usage: python -B -X utf8 high.py [S ...]"""
import sys
from pathlib import Path
src = (Path(__file__).parents[1] / 'attack66' / 'disc.py').read_text(encoding='utf8').replace('M, RHO, K = 48, .6, 12', 'M, RHO, K = 72, .7, 13').replace('J = 9\n', 'J = 10\n')
d = {'__name__': 'disc'}
exec(compile(src, 'disc', 'exec'), d)
V = d['pieces']('v')
for S in map(float, sys.argv[1:] or (12.5, 16)):
    t, lv, h = d['disc'](S, V)
    two = [(q, x[0] / S ** 2) for q, x in lv.items()]
    print('S %.1f all %.5f (gluon, any) %.5f levels<=2 pairs %.5f half %.0e' % (S, t / S ** 2, sum(x for q, x in two if min(q) == 0), sum(x for q, x in two if min(q) > 0 and max(q) <= 2), h), flush=True)
