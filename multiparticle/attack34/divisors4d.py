"""Step 3 in 4D. On sum(l_i t_i)=0: at a random point of {s_I=a} (a=-1; a=0, for pairs on each chiral branch) are ds_I (or d<ij>, d[ij]) and ds_J independent, J != I? Then the divisors meet in codimension 2."""
import numpy as np, itertools
rng=np.random.default_rng(1)
def cons(l,t): return (l.T@t).ravel()
def grad(l,t,I):                               # s_I = sum <ij>[ij]
    n=len(l); g=np.zeros((2,n,2),complex); v=0
    for i,j in itertools.combinations(I,2):
        a=l[i,0]*l[j,1]-l[i,1]*l[j,0]; b=t[i,0]*t[j,1]-t[i,1]*t[j,0]; v+=a*b
        g[0,i]+=b*np.array([l[j,1],-l[j,0]]); g[0,j]+=b*np.array([-l[i,1],l[i,0]]); g[1,i]+=a*np.array([t[j,1],-t[j,0]]); g[1,j]+=a*np.array([-t[i,1],t[i,0]])
    return v,g.ravel()
def spin(l,t,I,c):                             # <ij> (c=0) or [ij] (c=1)
    x=(l,t)[c]; i,j=I; g=np.zeros((2,len(l),2),complex); g[c,i]=[x[j,1],-x[j,0]]; g[c,j]=[-x[i,1],x[i,0]]; return x[i,0]*x[j,1]-x[i,1]*x[j,0],g.ravel()
def jac(l,t):
    n=len(l); J=np.zeros((4,2,n,2),complex)
    for a in (0,1):
        for b in (0,1): J[2*a+b,0,:,a]=t[:,b]; J[2*a+b,1,:,b]=l[:,a]
    return J.reshape(4,-1)
def point(n,f,a):
    x=rng.normal(size=(2,n,2))+1j*rng.normal(size=(2,n,2))
    for _ in range(60):
        v,g=f(*x); r=np.append(cons(*x),v-a)
        if abs(r).max()<1e-13: return x
        x=x-(np.linalg.pinv(np.vstack([jac(*x),g]))@r).reshape(x.shape)
for n in (5,6,7):
    chans=[I for k in range(2,n//2+1) for I in itertools.combinations(range(n),k) if 2*k<n or 0 in I]; worst=9;count=0
    for I in chans:
        cases=[(lambda l,t,I=I:grad(l,t,I),-1)]+([(lambda l,t,c=c,I=I:spin(l,t,I,c),0) for c in (0,1)] if len(I)==2 else [(lambda l,t,I=I:grad(l,t,I),0)])
        for f,a in cases:
            x=point(n,f,a); assert x is not None; top=np.vstack([jac(*x),f(*x)[1]]); top/=np.linalg.norm(top,axis=1)[:,None]
            for J in chans:
                if J==I: continue
                g=grad(*x,J)[1]; sv=np.linalg.svd(np.vstack([top,g/np.linalg.norm(g)]),compute_uv=False); worst=min(worst,sv[-1]); count+=1
    print('n',n,'channels',len(chans),'pairs tested',count,'smallest singular value of the 6 gradients %.1e'%worst)
