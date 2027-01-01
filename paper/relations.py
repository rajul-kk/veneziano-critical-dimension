"""Number of solutions of the one-leg relations of field theory, generic and with one leg soft, exact modulo a prime.  Usage: python relations.py"""
import itertools, random, math
p=2147483629
def kin(m,rng):
    # symmetric s, zero diagonal, zero row sums
    s=[[0]*m for _ in range(m)]
    for i in range(m-1):
        for j in range(i): s[i][j]=s[j][i]=rng.randrange(p)
    # last leg fixes rows 0..m-2, then s[1][0] fixes the last row
    tot=sum(s[i][j] for i in range(m-1) for j in range(i))
    s[1][0]=(s[1][0]-tot)%p; s[0][1]=s[1][0]
    for i in range(m-1): s[i][m-1]=s[m-1][i]=-sum(s[i][:m-1])%p
    return s
def canon(w):
    i=w.index(0); return w[i:]+w[:i]
def rank(rows):
    piv={}
    for r in rows:
        while r:
            c=min(r)
            if c not in piv:
                iv=pow(r[c],-1,p); piv[c]={k:v*iv%p for k,v in r.items()}; break
            f=r[c]
            for k,v in piv[c].items():
                x=(r.get(k,0)-f*v)%p
                if x: r[k]=x
                else: r.pop(k,None)
    return len(piv)
def run(n,soft,rng):
    if soft:
        s0=kin(n-1,rng); t=[rng.randrange(p) for _ in range(n-2)]; t.append(-sum(t)%p)
        s=[r+[0] for r in s0]+[t+[0]]          # leg n-1 soft: others do not see it
    else: s=kin(n,rng)
    cyc=[(0,)+q for q in itertools.permutations(range(1,n))]; ix={c:i for i,c in enumerate(cyc)}
    rows=[]
    for k in range(n):
        oth=[i for i in range(n) if i!=k]
        for q in itertools.permutations(oth[1:]):
            w=(oth[0],)+q; a={};b={};S=0
            for e in range(n-1):
                S=(S+s[k][w[e]])%p; c=ix[canon(w[:e+1]+(k,)+w[e+1:])]
                a[c]=1
                if S: b[c]=S
            rows+= [a,b]
    return len(cyc)-rank(rows)
rng=random.Random(5)
for n in (4,5,6,7): print(n,math.factorial(n-3),run(n,False,rng),run(n,True,rng))
