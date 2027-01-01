"""Checks the numbers used in the section on eight dimensions. Usage: python eight.py"""
from fractions import Fraction as Q
from itertools import product
import random
random.seed(1)

def weight2(N, terms, H):
    """2w = 24 C + 24 H - sum f, for lines given as (number of vectors, norm)."""
    C = sum(Q(n*l) for n, l in terms)/(2*N)
    return 24*C + 24*H - sum(n for n, _ in terms)
assert weight2(16, [(480, 2)], 1) == 264            # II_{18,2}
assert weight2(8, [(240, 2)], 1) == 504             # II_{10,2}
for N, a, b in ((8, 248, 8), (7, 228, 10)):          # U+U+D_N: norm 2 roots, norm 1 vectors
    assert weight2(N, [(2*N*(N-1), 2)], 1) == a and weight2(N, [(2*N, 1)], 0) == b
print('weights ok; N_V=18:', Q(264, 2), ' N_V=10:', Q(248+8, 2), ' N_V=9 at most', Q(238, 2), 'needed', Q(255, 2))

def mul(A, B):
    n = len(B); r = [0]*n
    for i, a in enumerate(A):
        if a:
            for j in range(n-i): r[i+j] += a*B[j]
    return r
n = 12
s3 = [1]+[240*sum(d**3 for d in range(1, m+1) if m % d == 0) for m in range(1, n)]
inv = [1]+[0]*(n-1)
for _ in range(24):                                  # 1/prod(1-q^k)^24
    for k in range(1, n):
        for m in range(k, n): inv[m] += inv[m-k]
assert mul(s3, inv)[1] == 264 and mul(mul(s3, s3), inv)[1] == 504
print('independent: E4/Delta and E4^2/Delta have constant terms 264, 504')

# mod 2 on H^6: for a root w, {r : r.w even} is closed under reflections and has density 32/63
q = lambda x: sum(x[2*i]*x[2*i+1] for i in range(6)) % 2
w = (1, 1) + (0,)*10
R = [x for x in product((0, 1), repeat=12) if q(x)]
even = [x for x in R if (x[0] + x[1]) % 2 == 0]
assert q(w) and len(R) == 2016 and len(even) == 1024 and Q(1024, 2016) == Q(128, 252)
print('density 32/63 occurs for {r.w even}: weight and closure alone do not exclude II_{10,2}')

# N=7, p=2: four vectors of D7 orthogonal to e1-e2 with even Gram matrix of determinant 1 mod 8
def det(M):
    M = [[Q(x) for x in r] for r in M]; d = Q(1)
    for i in range(len(M)):
        p = next((j for j in range(i, len(M)) if M[j][i]), None)
        if p is None: return Q(0)
        if p != i: M[i], M[p] = M[p], M[i]; d = -d
        d *= M[i][i]
        for j in range(i+1, len(M)):
            f = M[j][i]/M[i][i]; M[j] = [a-f*b for a, b in zip(M[j], M[i])]
    return d
dot = lambda a, b: sum(x*y for x, y in zip(a, b))
while True:
    v = []
    while len(v) < 4:
        a = random.randint(-1, 1); x = [a, a]+[random.randint(-1, 1) for _ in range(5)]
        if sum(x) % 2 == 0: v.append(x)
    if det([[dot(a, b) for b in v] for a in v]) % 8 == 1: break
print('H+H at 2 inside D7, orthogonal to e1-e2:', v)

print('N_V=11: 2w <=', 84*0.5**0.5, 'needed 257')
