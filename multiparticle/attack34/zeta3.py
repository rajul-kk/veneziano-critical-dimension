"""n=5 candidate obeying BCJ and supersymmetry: Delta = (zeta_3 part of F) A^SYM. Its boost weight in each adjacent pair; Theorem 34 needs >= 2."""
import numpy as np, itertools
from susy_boost import kin,boost,br,sq,rng,forms,ten4
from ray5 import h,B
def F(s):                                      # s = s12,s13,s23,s24,s34; rows and columns (1,2,3,4,5),(1,3,2,4,5)
    def row(x,z1,y,u,v):
        t=x+y+z1; return (x*v*B(x,y+1)*B(t+1,v)*h(-u,x,t+1,x+y+1,t+v+1), z1*u*B(x+1,y+1)*B(t+1,v+1)*h(1-u,x+1,t+1,x+y+2,t+v+2))
    a,b,c,d,e=[complex(q) for q in s]; p,q=row(a,b,c,d,e),row(b,a,c,e,d); return np.array([[p[0],p[1]],[q[1],q[0]]])
Z3=1.2020569031595942; EPS=(.04,.08,.12)
def M3(s):                                     # odd part of F = zeta_3 M_3 e^3 + O(e^5); orders 5, 7 removed
    o=np.array([(F(e*s)-F(-e*s)).ravel()/2/e**3 for e in EPS]); return (np.linalg.solve(np.array([[1,e**2,e**4] for e in EPS]),o)[0]/Z3).real
mon=list(itertools.combinations_with_replacement(range(5),3)); X=[rng.uniform(-1,1,5) for _ in range(45)]
V=np.array([[x[a]*x[b]*x[c] for a,b,c in mon] for x in X]); Y=np.array([M3(x) for x in X])
C,_,rk,_=np.linalg.lstsq(V[:38],Y[:38],rcond=None); print('cubic fit rank',rk,'of',len(mon),' error on 7 held-out points %.1e'%abs(V[38:]@C-Y[38:]).max())
print('distance of coefficients from integers %.1e'%abs(C-C.round()).max()); C=C.round()
pt=lambda l,o:1/np.prod([br(l[o[i]],l[o[(i+1)%5]]) for i in range(5)])
def delta(l,t):
    s=[br(l[i],l[j])*sq(t,i,j) for i,j in ((0,1),(0,2),(1,2),(1,3),(2,3))]; M=(np.array([s[a]*s[b]*s[c] for a,b,c in mon])@C).reshape(2,2)
    return M@[pt(l,(0,1,2,3,4)),pt(l,(0,2,1,3,4))]
l,t=kin(5)
f=lambda k:abs(delta(np.roll(l,-k,0),np.roll(t,-k,0))[0]); print('cyclic symmetry of Delta(12345): ratios',[round(f(k)/f(0),8) for k in range(5)])
for i in range(5):
    l,t=kin(5); G=rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); v=[]
    for z in (1e2,1e4): L,T=boost(l,t,(i,(i+1)%5),z,G); v.append(abs(delta(L,T)[0])*abs(ten4(forms(L.T))).max())
    print('pair',(i+1,(i+1)%5+1),'exponent %.3f'%(np.log(v[1]/v[0])/np.log(100)))
