"""Signs of lem:four, prop:W (n=4), falloff/crossing bound and the degenerate boost, with Gamma functions. Usage: python check.py"""
from mpmath import mp, mpf, mpc, gamma, sin, pi, exp, log, rf, quad, inf
import random
mp.dps=40
s=lambda x: sin(pi*x)
B=lambda x,y: gamma(x)*gamma(y)/gamma(x+y)
def trees(a,b,c,p,q):
    """integrand y^(a+p)(1-y)^(b+q), X=0, leg2=1, X'=inf, leg1=y; a+b+c=delta; pole at inf in s_{1X'}=-a-b"""
    # order X,1,2: 0<y<1 ; X,2,1: y>1 ; 1,X,2: y<0. integer powers keep their signs
    F12=B(a+p+1,b+q+1)
    F21=(-1)**q*B(b+q+1,-a-b-p-q-1)
    G=(-1)**p*B(a+p+1,-a-b-p-q-1)
    return F12,F21,G
random.seed(3); worst=0
for _ in range(200):
    p,q,d=[random.randint(-4,4) for _ in range(3)]
    a=mpf(random.random()*6-3); b=mpf(random.random()*6-3); c=d-a-b
    F12,F21,G=trees(a,b,c,p,q)
    e=[F12+s(a+b)/s(b)*G, F21-s(a)/s(b)*G, F12+exp(1j*pi*b)*F21+exp(-1j*pi*a)*G,
       F12+s(c)/s(a+c)*G, (F12+s(c)/s(a+c)*G)]
    worst=max(worst,max(abs(x) for x in e)/(abs(F12)+abs(F21)+abs(G)))
print("eq FG, FGgen(1), W4: worst relative residual",mp.nstr(worst,3))
# four-gluon: A(1234)=G(s12)G(s23)/G(1+s12+s23)*t8 ; residue sign -(-1)^n
for n in range(1,5):
    t=mpf('0.37'); h=mpf(10)**-15; A=lambda x,y: gamma(x)*gamma(y)/gamma(1+x+y)
    print("n",n,"Res A(1234)/Res A(2134)",mp.nstr(A(-n+h,t)/A(-n+h,n-t-h),8),"expected",-(-1)**n)
# (C) and (H1) at n=4: b large enough
b=mpf('6.3');p,q=1,-2
for ph in (0,30,90,150,170,180):
    r=[]
    for R in (200,400,800):
        z=R*exp(1j*pi*ph/180)+mpf('0.31')
        F12,F21,G=trees(z,b,None,p,q)
        r.append((log(abs(F12)),log(abs(G))+pi*abs(mp.im(z))))
    print("arg a",ph,"slope F12",mp.nstr((r[2][0]-r[1][0])/log(2),5),"slope e^{pi|Im a|}G",mp.nstr((r[2][1]-r[1][1])/log(2),5))
