"""Share of the one-loop cut that two gluons can make, from the kept part g_n(q^2) of reggeon.py, EXCHANGE.md. Usage: python -X utf8 kept.py S profile (profile: gluonloop.py S 99 6 profile)"""
import json, os, pickle, sys
import numpy as np
from scipy.interpolate import CubicSpline
D={}
for l in open(os.path.dirname(os.path.abspath(__file__))+'/reggeon_grid.txt'): mode,n,_,_,_,Q,k=json.loads(l); D[mode,n]=np.log(k)
Q=np.log(Q); N={a:sorted(n for b,n in D if b==a) for a in ('par','perp')}
C={a:CubicSpline(np.log(N[a]),[D[a,n] for n in N[a]],bc_type='natural') for a in N}
def kept(n):
    """g_n(q^2), polarisation average; interpolated in n, extrapolated above the last level"""
    if n<3: return np.ones_like
    a=C['par'](np.log(n)); t=N['perp'][-1]; b=C['perp'](np.log(n)) if n<=t else a+D['perp',t]-D['par',t]
    s=CubicSpline(Q,np.log(np.exp(a)/8+7*np.exp(b)/8)); return lambda x: np.exp(s(np.log(np.clip(x,1e-3,30))))
if __name__=='__main__':
    S=float(sys.argv[1]); P,prof=pickle.load(open(sys.argv[2],'rb')); T=sum(P.values()); g={n:kept(n) for p in P for n in p}; both=six=low=far=0; rows={}
    for (n,m),v in P.items():
        x,w=np.array(prof[n,m]).T; w=v*w/w.sum(); b=(w*g[n](x)*g[m](x)).sum(); l=(w*g[m](x)).sum(); both+=b; six+=v if m==0 else b; low+=l; far+=v*(n>N['perp'][-1])
        r=rows.setdefault(m,[0,0]); r[0]+=v; r[1]+=l
    print('S',S,'every/S^2 %.6f'%T,'two %.3f six %.3f lower level in S2 %.3f; loop on extrapolated levels %.3f'%(both/T,six/T,low/T,far/T))
    for m,(v,l) in sorted(rows.items()): print('row',m,'S*Im A/S^2 %.3f kept %.3f'%(v*S,l/v))
