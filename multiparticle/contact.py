"""Insertion rank of leg 1 for the contact example of Proposition 44 at n points, exact mod p. Usage: python contact.py n"""
import itertools,random,sys
from extend7 import P, rank
import numpy as np
n=int(sys.argv[1]); R=random.Random(5); L=range(1,n+1); F=frozenset
def kin():
    s={F(q):R.randrange(P) for q in itertools.combinations(L,2)}
    a,b,c=n-2,n-1,n
    for i in range(1,n-2): s[F((i,c))]=-sum(s[F((i,j))] for j in L if j not in(i,c))%P
    r=[sum(s[F((x,j))] for j in range(1,n-2))%P for x in(a,b,c)]; h=pow(2,-1,P)
    s[F((a,b))]=(r[2]-r[0]-r[1])*h%P; s[F((a,c))]=(r[1]-r[0]-r[2])*h%P; s[F((b,c))]=(r[0]-r[1]-r[2])*h%P
    for i in L: assert sum(s[F((i,j))] for j in L if j!=i)%P==0
    return s
s=kin()
from functools import lru_cache
def inv(I): return sum(s[F(q)] for q in itertools.combinations(I,2))%P
# Berends-Giele currents of the bi-adjoint scalar, last leg removed
@lru_cache(None)
def phi(a,b):
    if len(a)==1: return int(a==b)
    if set(a)!=set(b): return 0
    t=0
    for i in range(1,len(a)):
        A,B=a[:i],a[i:]
        if set(b[:i])==set(A): t+=phi(A,b[:i])*phi(B,b[i:])
        j=len(a)-i
        if set(b[:j])==set(B): t-=phi(B,b[:j])*phi(A,b[j:])
    if len(a)==n-1: return t%P
    return t*pow(inv(a),-1,P)%P
def word(o):
    k=o.index(n); return o[k+1:]+o[:k]
R2=random.Random(3); cols=[tuple(R2.sample(range(1,n),n-1)) for _ in range(n+3)]
def row(o): return [phi(word(o),c) for c in cols]
def mixed(o):
    t=[0]*len(cols)
    for k in range(n):
        p=list(o); q=F((p[k],p[(k+1)%n])); p[k],p[(k+1)%n]=p[(k+1)%n],p[k]
        t=[(x+s[q]**2*y)%P for x,y in zip(t,row(tuple(p)))]
    return t
rest=tuple(range(2,n+1)); ins=[rest[:k]+(1,)+rest[k:] for k in range(n-1)]
f=np.array([row(o) for o in ins],dtype=np.int64); m=np.array([mixed(o) for o in ins],dtype=np.int64)
print(n,'insertion rank: field theory',rank(f),'expected',n-3,'| deformed',rank((f+12345*m)%P),'of',n-1)
