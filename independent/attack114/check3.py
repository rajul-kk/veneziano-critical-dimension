"""(a) sign condition in Lorentzian signature without a leg at rest; (b) lem:four FG with a non-integer delta fails; (c) satellite of four gluons vs E, H1, H3, C. Usage: python check3.py"""
import numpy as np
from mpmath import mp, gamma, sin, pi, exp, log, mpf, im
rng=np.random.default_rng(2); g=np.diag([-1.]+[1.]*9)
q=np.r_[1,1,np.zeros(8)]/2**.5; qt=np.r_[1,-1,np.zeros(8)]/2**.5   # q.qt=-1
d=lambda x,y:x@g@y; T=lambda v:np.r_[0,0,v]
for n in (5,6,7):
    m=n-2; vs=[30*rng.normal(size=8) for _ in range(m)]; k=20.
    # massless b_r = -(e_r q + f_r qt)+v_r with 2 e f = v^2 ; last one of opposite sign fixed by sum zero
    ok=False
    for _ in range(100000):
        e=np.exp(rng.normal(size=m-1)*.5); vs=[rng.normal(size=8) for _ in range(m)]
        f=np.array([v@v/2/x for v,x in zip(vs,e)]); E,F=e.sum(),f.sum()
        vs[-1]*=(2*E*F)**.5/np.linalg.norm(vs[-1])
        P=-sum(vs); 
        b=[-(e[r]*q+f[r]*qt)+T(vs[r]) for r in range(m-1)]+[E*q+F*qt+T(vs[-1])]
        # legs i,j: massless, no net q,qt part; v_j with v_j^2=v_i^2, v_i+v_j=P
        w=rng.normal(size=8); w-=P*(w@P)/(P@P); vj,vi=P/2+w,P/2-w; x=(vj@vj/2)**.5
        pj=x*(q+qt)+T(vj); pi_=-x*(q+qt)+T(vi); L=[pi_,pj]+b
        c=[2*x*d(q,y) for y in b]; dd=[2*x*d(qt,y) for y in b]
        ok=all(np.cumsum(c)[:-1]>0) and all(np.cumsum(dd)[:-1]>0); 
        if ok: break
    print("n",n,"sign condition",ok,"P^2/scale",round(P@P,2),"max |p^2|",max(abs(d(y,y)) for y in L),"|sum p|",np.abs(sum(L)).max())
mp.dps=30
A=lambda x,y: gamma(x)*gamma(y)/gamma(1+x+y)
for c in (0,1):
  for t in (mpf('1.5'),mpf('3.6')):
    def G(a): u=-t-a; return A(a,u)*(1+c*a*t*u)      # legs 1,2 not adjacent: poles in a and u
    r=[log(abs(G(R*1j)))+pi*R for R in (200,400)]
    # full amplitude has t8 F^4 ~ z^2
    print("satellite" if c else "string","P^2",t,"power of e^{pi|Im|}A(1324) incl. z^2:",mp.nstr((r[1]-r[0])/log(2)+2,4))
