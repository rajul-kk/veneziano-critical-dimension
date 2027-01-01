"""Lean checks for this project. Lean and Mathlib live in ~/.lean-mathlib (or LEAN_MATHLIB).

python -B -X utf8 prove.py check [File.lean ...]   compile, allow only the three standard axioms, compare with LEDGER.md
python -B -X utf8 prove.py try "(x : ℝ) : 0 ≤ x ^ 2"   let Lean search for a proof of one statement
"""
import os
import re
import subprocess
import sys
import time
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOME = Path(os.environ.get('LEAN_MATHLIB', Path.home() / '.lean-mathlib'))
STANDARD = {'propext', 'Classical.choice', 'Quot.sound'}
HEADER = 'import Mathlib.Tactic\nimport Mathlib.Analysis.PSeries\n'
AUDIT = '''
open Lean Elab Command in
run_cmd do
  for (n, c) in (← getEnv).constants.map₂.toList do
    if c matches .thmInfo _ then
      unless n.isInternalDetail do
        let ax ← liftCoreM (collectAxioms n)
        logInfo m!"AUDIT {n} {ax.toList}"
'''
META = 'module\nmeta import Lean.Elab.Command\nmeta import Lean.Util.CollectAxioms\n'
TACTICS = ['norm_num', 'omega', 'ring', 'positivity', 'simp', 'linarith', 'nlinarith', 'field_simp; ring',
           'decide', 'constructor <;> nlinarith', 'intros; omega', 'intros; nlinarith', 'aesop', 'grind', 'exact?']


def lean(source):
    """Compile Lean source given as text; returns the output."""
    env = dict(os.environ, ELAN_HOME=str(HOME / 'elan'))
    run = subprocess.run([str(HOME / 'elan/bin/lake.exe'), 'env', 'lean', '--stdin'], input=source, cwd=HOME / 'workspace',
                         env=env, capture_output=True, text=True, encoding='utf8')
    return run.stdout + run.stderr


def check(files):
    ledger = (HERE / 'LEDGER.md').read_text(encoding='utf8')
    claimed = set(re.findall(r'`(\w+(?:\.\w+)*)` \(Lean\)', ledger))
    proved, bad = set(), False
    for f in files:
        start = time.time()
        source = (HERE / f).read_text(encoding='utf8')
        out = lean(re.sub(r'^module\n', META, source, count=1, flags=re.M) + AUDIT)
        found = {n: {a for a in ax.split(', ') if a} for n, ax in re.findall(r'AUDIT (\S+)\s+\[([^\]]*)\]', out.replace('\n ', ''))}
        errors = [m.strip() for m in re.split(r'^(?=<stdin>:)', out, flags=re.M) if re.match(r'.*(: error|declaration uses)', m)]
        dirty = {n: ax - STANDARD for n, ax in found.items() if ax - STANDARD}
        if errors or dirty or not found:
            bad = True
            print('%s: FAILED\n%s\n%s' % (f, '\n'.join(errors) or out[-1500:], dirty or ''))
        else:
            proved |= set(found)
            print('%s: %d theorems, only standard axioms, %.0f s' % (f, len(found), time.time() - start))
    if set(files) == {p.name for p in HERE.glob('*.lean')} and claimed - proved:
        bad = True
        print('LEDGER.md names theorems that Lean has not proved: %s' % sorted(claimed - proved))
    return bad


def attempt(statement):
    source, lines = HEADER, {}
    reals = [v for names in re.findall(r'\(([\w ]+) : ℝ\)', statement) for v in names.split()]
    squares = ', '.join(['sq_nonneg %s' % v for v in reals] + ['sq_nonneg (%s %s %s)' % (a, s, b) for a, b in combinations(reals, 2) for s in '+-'])
    for t in TACTICS + ['nlinarith [%s]' % squares, 'intros; nlinarith [%s]' % squares]:
        lines[source.count('\n') + 1] = t
        source += 'set_option maxHeartbeats 100000 in example %s := by %s\n' % (statement, t)
    out = lean(source)
    failed = {int(n) for n in re.findall(r'<stdin>:(\d+):\d+: error', out)}
    good = [t for n, t in lines.items() if n not in failed]
    print('proved by: %s' % '; or '.join(good) if good else 'no proof found (this does not mean that the statement is false)')
    if 'exact?' in good:
        print(*re.findall(r'Try this:\s*(.*)', out), sep='\n')
    return not good


if __name__ == '__main__':
    if len(sys.argv) > 2 and sys.argv[1] == 'try':
        sys.exit(attempt(sys.argv[2]))
    if len(sys.argv) > 1 and sys.argv[1] == 'check':
        sys.exit(check(sys.argv[2:] or sorted(p.name for p in HERE.glob('*.lean'))))
    sys.exit(__doc__)
