"""det F at n=5 (3F2) and n=6 (Gauss-Jacobi) against the Gamma product, and the twisted period relation at n=5."""
import mpmath as mp, numpy as np, itertools, random
from math import factorial, gamma, pi, sin
from scipy.special import roots_jacobi
def full(n,s):                       # s_ij for i<j<n except s_{1,n-1}; fill the rest by momentum conservation
    s=dict(s); s[1,n-1]=-sum(s.values())
    g=lambda i,j:s[min(i,j),max(i,j)]
    for i in range(1,n): s[i,n]=-sum(g(i,j) for j in range(1,n) if j!=i)
    return s
S=lambda s,I:sum(s[i,j] for i,j in itertools.combinations(sorted(I),2))
def detform(n,s,g=mp.gamma,b=None):
    a,b=1,n-1; r=mp.mpf(1); mid=range(2,n-1)
    for k in range(0,n-2):
        for T in itertools.combinations(mid,k):
            for ex,sg in (((),1),((a,),1),((b,),1),((n,),-1)):
                I=T+ex
                if len(I)<2 or len(I)>n-2: continue
                m=factorial(len(I)-2)*factorial(n-len(I)-2)
                r*=g(1+S(s,I))**m if sg>0 else g(1-S(s,I))**(-m)
    return r
def F5(s,b=4):                       # rows (1,rho,b,c)
    g=lambda i,j:s[min(i,j),max(i,j)]
    M=mp.matrix(2)
    for r,(p,q) in enumerate(((2,3),(3,2))):
        x,y,z,u,v=g(1,p),g(p,q),g(1,q),g(p,b),g(q,b); t=x+y+z
        d=x*v*mp.beta(x,y+1)*mp.beta(t+1,v)*mp.hyp3f2(-u,x,t+1,x+y+1,t+v+1,1)
        o=z*u*mp.beta(x+1,y+1)*mp.beta(t+1,v+1)*mp.hyp3f2(1-u,x+1,t+1,x+y+2,t+v+2,1)
        M[r,r]=d; M[r,1-r]=o
    return M
def KLT(s,f):
    a,b,c=s[1,2],s[1,3],s[2,3]
    return mp.matrix([[f(a)*f(b+c),f(a)*f(b)],[f(a)*f(b),f(b)*f(a+c)]])
if __name__=='__main__':
    random.seed(1)
    for _ in range(4):
        s=full(5,{k:mp.mpf(random.randint(5,60))/97 for k in ((1,2),(1,3),(2,3),(2,4),(3,4))})
        print('n=5 det/Gamma product',mp.nstr(mp.det(F5(s))/detform(5,s),12))
    for _ in range(3):
        s=full(5,{k:mp.mpf(random.choice([-1,1])*random.randint(1,12))/101 for k in ((1,2),(1,3),(2,3),(2,4),(3,4))})
        neg={k:-v for k,v in s.items()}
        lhs=F5(s,4)*KLT(s,lambda x:x)**-1*F5(neg,5).T
        rhs=KLT(s,lambda x:mp.sin(mp.pi*x)/mp.pi)**-1
        print('n=5 twisted period lhs/rhs',[mp.nstr(lhs[i,j]/rhs[i,j],10) for i in (0,1) for j in (0,1)])
    # n=6: z1=0,z5=1; F_sigma = int KN * sum_beta over the MSS integrand permutations
    def F6(s,N=36):
        g=lambda i,j:s[min(i,j),max(i,j)]
        perms=list(itertools.permutations((2,3,4))); M=np.zeros((6,6))
        for r,P in enumerate(perms):
            # z_P2=y3, z_P1=y2 y3, z_P0=y1 y2 y3
            e1=g(1,P[0])-1; e2=S(s,(1,P[0],P[1]))-1; e3=S(s,(1,)+P)-1
            f1=g(P[0],P[1])-1; f2=g(P[1],P[2])-1; f3=g(P[2],5)-1
            nd=[roots_jacobi(N,f,e) for e,f in ((e1,f1),(e2,f2),(e3,f3))]
            y=[(1+n_)/2 for n_,_ in nd]; w=[w_/2**(e+f+1) for (_,w_),(e,f) in zip(nd,((e1,f1),(e2,f2),(e3,f3)))]
            Y1,Y2,Y3=np.meshgrid(*y,indexing='ij'); W=w[0][:,None,None]*w[1][None,:,None]*w[2][None,None,:]
            z={1:0*Y1,P[0]:Y1*Y2*Y3,P[1]:Y2*Y3,P[2]:Y3,5:0*Y1+1}
            # KN without the Jacobi weight; Jacobian y2 y3^2; compensate the shifted (-1) exponents
            base=W*(1-Y1*Y2)**g(P[0],P[2])*(1-Y1*Y2*Y3)**g(P[0],5)*(1-Y2*Y3)**g(P[1],5)
            base=base*Y1*Y2*Y3*(1-Y1)*(1-Y2)*(1-Y3)*Y2*Y3**2
            for c,Q in enumerate(perms):
                a,b,d=Q; zz=lambda i,j:z[j]-z[i]
                I=g(1,a)/zz(1,a)*(g(1,b)/zz(1,b)+g(a,b)/zz(a,b))*g(d,5)/zz(d,5)
                M[r,c]=(base*I).sum()
        return M
    for _ in range(3):
        s=full(6,{k:random.randint(100,190)/100 for k in itertools.combinations(range(1,6),2) if k!=(1,5)})
        for N in (24,40): print('n=6 N',N,'det/Gamma product',np.linalg.det(F6(s,N))/float(detform(6,s)))
