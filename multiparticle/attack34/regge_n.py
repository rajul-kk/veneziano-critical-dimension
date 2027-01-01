"""Step 4. Frame z_2=0, z_n=1, z_1=infinity, s_2j = z c_j + ..., c_j > 0 (j = 3..n-1): z^{s12} F -> M with an explicit convergent integral.
Compares det M (quadrature, n=4,5,6) with the limit of the Gamma-function determinant, and checks the exponent identity for n <= 7."""
import itertools, math, random, numpy as np
from math import factorial as f, gamma
from scipy.special import roots_genlaguerre, roots_jacobi
random.seed(3)
def setup(n):
    rho=tuple(range(3,n)); s={p:random.uniform(1,2) for p in itertools.combinations(rho+(n,),2)}; c={j:random.uniform(.4,1.6) for j in rho}; return rho,s,c
S=lambda s,I:sum(s[p] for p in itertools.combinations(sorted(I),2))
subs=lambda r:[T for k in range(1,len(r)+1) for T in itertools.combinations(r,k)]
def limit(n,rho,s,c):
    full=rho+(n,); s12=S(s,full); val=1; ex=0
    for T in subs(rho):
        k=len(T); m=f(k-1)*f(n-3-k); kap=S(s,T)+S(s,[j for j in full if j not in T])-s12
        val*=sum(c[j] for j in T)**(m*kap); ex+=m*kap
        if k>1: val*=gamma(1+S(s,T))**(f(k-2)*f(n-k-2))
        val*=gamma(1+S(s,T+(n,)))**(f(k-1)*f(n-k-3))
    return val,ex,-f(n-3)*s12
def M(n,rho,s,c,N=36):
    full=rho+(n,); s12=S(s,full); g=lambda i,j:s[min(i,j),max(i,j)]; P=list(itertools.permutations(rho)); k=n-3; out=np.zeros((len(P),)*2)
    for r,o in enumerate(P):                                  # x_{o1}>x_{o2}>...>0: x = r, r u1, r u1 u2
        ax=[]
        for a in range(1,k):                                   # u_a: power from legs o[a..], (1-u)^{s-1}
            e=S(s,o[a:]+(n,))+(k-a)-1; fl=g(o[a-1],o[a])-1; x,w=roots_jacobi(N,fl,e); ax.append(((1+x)/2,w/2**(e+fl+1)))
        t,wt=roots_genlaguerre(12,s12-1)
        G=np.meshgrid(t,*[a[0] for a in ax],indexing='ij'); W=np.ones_like(G[0])
        for d,w in enumerate([wt]+[a[1] for a in ax]): W=W*w.reshape([-1 if q==d else 1 for q in range(k)])
        y=[np.ones_like(G[0])]
        for u in G[1:]: y.append(y[-1]*u)                      # x_a / r
        K=sum(c[j]*y[a] for a,j in enumerate(o)); R=G[0]/K; W=W/K**s12
        X={j:R*y[a] for a,j in enumerate(o)}
        W=W*R**k                                               # measure r^{k-1} dr, poles r^{-k}, weight r^{s12-1}
        for a,b in itertools.combinations(range(k),2):
            ub=y[b]/y[a]; W=W*((1-ub) if b==a+1 else (1-ub)**g(o[a],o[b]))
        for q,b in enumerate(P):
            I=1
            for h_,m in enumerate(b): I=I*(c[m]+sum(g(m,l)/(X[l]-X[m]) for l in b[:h_]))
            out[r,q]=(W*I).sum()
    return out
for n in (4,5,6):
    for _ in range(2):
        a=setup(n); v,e,x=limit(n,*a); d=[np.linalg.det(M(n,*a,N)) for N in ((8,) if n==4 else (24,40))]
        print('n',n,'det M / Gamma limit',[q/v for q in d],'det M %.4g'%v)
for n in (4,5,6,7): a=setup(n); _,e,x=limit(n,*a); print("n",n,"sum m kappa + (n-3)! s12 =",round(e-x,9))
