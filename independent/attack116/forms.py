"""Independent check of the weight identities from explicit vector-valued forms. Usage: python forms.py"""
from fractions import Fraction as F
from math import comb
T=80  # exponents in units 1/8, up to q^10
def mul(a,b):
    r=[0]*T
    for i,x in enumerate(a):
        if x:
            for j in range(T-i): r[i+j]+=x*b[j]
    return r
def pw(a,n):
    r=[1]+[0]*(T-1)
    for _ in range(n): r=mul(r,a)
    return r
t3=[0]*T; t2=[0]*T
for n in range(-9,10):
    if 4*n*n<T: t3[4*n*n]+=1
    if (2*n+1)**2<T: t2[(2*n+1)**2]+=1
t4=[x*(-1)**(i//4) for i,x in enumerate(t3)]
sig=lambda n,k:sum(d**k for d in range(1,n+1) if n%d==0)
def lev(c): 
    r=[0]*T
    for i,x in enumerate(c):
        if 8*i<T: r[8*i]=x
    return r
E4=lev([1]+[240*sig(n,3) for n in range(1,10)]); E8=mul(E4,E4)
p=[1]+[0]*(T-1)
for _ in range(24):
    for k in range(8,T,8):
        for m in range(k,T): p[m]+=p[m-k]     # q/Delta
one=[1]+[0]*(T-1)
def comps(m):
    a,b,c=pw(t3,m),pw(t4,m),pw(t2,m)
    return [(x+y)//2 for x,y in zip(a,b)],[(x-y)//2 for x,y in zip(a,b)],[x//2 for x in c]
# F = theta_{D_m} * h with m = -N mod 8, weight m/2 + wt(h) = -N/2; f[i] is exponent i/8-1
for N,m,h in ((8,8,E4),(8,16,one),(7,1,E8),(7,9,E4),(7,17,one)):
    z,v,s=(mul(mul(c,h),p) for c in comps(m))
    c00,d1,d2=z[8],z[0],v[4]
    pol=[(i-8,x) for i,x in enumerate(s) if x and i<8]
    a,b=((248,8) if N==8 else (228,10))
    print(f'D{N}, m={m}: c(0,0)={c00} norm2={d1} norm1={d2} spinor polar(1/8 units)={pol}; {a}d1+{b}d2={a*d1+b*d2}')
    if not pol: assert c00==a*d1+b*d2
