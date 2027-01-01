"""Exact (mod p) maximal residues of the open-superstring 4- and 5-gluon amplitudes from F x Berends-Giele A_YM.
Measures the degree across each channel: 'pp' scales only crossing p.p, 'all' scales every crossing p.p, eps.p, eps.eps. Also gauge invariance and pairing."""
import itertools, random
P=2147483629; random.seed(2); inv=lambda x:pow(x%P,-1,P); h=inv(2); rnd=lambda:random.randrange(1,P)
def nulls(rows,D):
    M=[[x%P for x in r] for r in rows]; piv=[]; r=0
    for j in range(D):
        k=next((i for i in range(r,len(M)) if M[i][j]),None)
        if k is None: continue
        M[r],M[k]=M[k],M[r]; c=inv(M[r][j]); M[r]=[x*c%P for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][j]: c=M[i][j]; M[i]=[(x-c*y)%P for x,y in zip(M[i],M[r])]
        piv.append(j); r+=1
        if r==len(M): break
    assert all(any(m[:D]) or not m[D] for m in M),'inconsistent'
    return M[:r],piv
def rand(rows,D,hom=False):
    rows=[r[:D]+[0 if hom else r[D]] for r in rows]; M,piv=nulls(rows,D); x=[rnd() for _ in range(D)]
    for j in piv: x[j]=0
    y=x[:]
    for m,j in zip(M,piv): y[j]=(-sum(a*b for a,b in zip(m,x))-m[D])%P
    return y
class Kin:
    def __init__(s,n):
        s.n=n; N=range(1,n+1); s.ix={}
        for a,b in itertools.combinations(N,2): s.ix['s',a,b]=len(s.ix)
        for a in N:
            for b in N:
                if a!=b: s.ix['p',a,b]=len(s.ix)
        for a,b in itertools.combinations(N,2): s.ix['e',a,b]=len(s.ix)
        s.D=len(s.ix); s.cons=[]
        for a in N: s.cons+= [s.row([('s',min(a,b),max(a,b)) for b in N if b!=a]),s.row([('p',a,b) for b in N if b!=a])]
    def row(s,ks,c=0):
        v=[0]*(s.D+1)
        for k in ks: v[s.ix[k]]+=1
        v[s.D]=c; return v
    def level(s,I,k): return s.row([('s',a,b) for a,b in itertools.combinations(sorted(I),2)],k)
    def direction(s,cuts,I,kind):
        inn=lambda a,b:(a in I)==(b in I)
        z=[k for k in s.ix if inn(k[1],k[2]) or (kind=='pp' and k[0]!='s')]
        return rand(s.cons+[s.level(J,0) for J,_ in cuts]+[s.row([k]) for k in z],s.D,True)
def AYM(K,x,o,gauge=None):               # colour-ordered, vectors in the basis p1..p_{n-1}, eps1..eps_n with Gram matrix g
    n=K.n; m=2*n-1; v=lambda t,a,b:x[K.ix[t,min(a,b),max(a,b)] if t!='p' else K.ix[t,a,b]]
    g=[[0]*m for _ in range(m)]
    for a in range(1,n):
        for b in range(1,n):
            if a!=b: g[a-1][b-1]=v('s',a,b)*h%P
        for i in range(1,n+1): g[a-1][n-2+i]=g[n-2+i][a-1]=v('p',i,a) if i!=a else 0
    for i,j in itertools.combinations(range(1,n+1),2): g[n-2+i][n-2+j]=g[n-2+j][n-2+i]=v('e',i,j)
    dot=lambda A,B:sum(A[i]*sum(g[i][j]*B[j] for j in range(m)) for i in range(m))%P
    mom=lambda i:[1 if j==i-1 else 0 for j in range(m)] if i<n else [-1 if j<n-1 else 0 for j in range(m)]
    pol=lambda i:mom(i) if i==gauge else [1 if j==n-2+i else 0 for j in range(m)]
    k={};J={}
    for a in range(n-1): k[a,a+1]=mom(o[a]);J[a,a+1]=pol(o[a])
    for L in range(2,n):
        for a in range(0,n-L):
            b=a+L; k[a,b]=[sum(z)%P for z in zip(*(mom(o[c]) for c in range(a,b)))]; T=[0]*m
            for c in range(a+1,b):
                X,Y,kX,kY=J[a,c],J[c,b],k[a,c],k[c,b]; u,w,xy=dot(kY,X),dot(kX,Y),dot(X,Y)*h
                T=[(t+u*Yi+xy*p-w*Xi-xy*q)%P for t,Xi,Yi,p,q in zip(T,X,Y,kX,kY)]
                for d in range(c+1,b):
                    A,B,C=J[a,c],J[c,d],J[d,b]; ac,ab,bc=dot(A,C),dot(A,B)*h,dot(B,C)*h
                    T=[(t+ac*q-ab*r-bc*p)%P for t,p,q,r in zip(T,A,B,C)]
            if L<n-1: q=inv(dot(k[a,b],k[a,b])*h); T=[t*q%P for t in T]
            J[a,b]=T
    return dot(J[0,n-1],pol(o[n-1]))
binc=lambda p,k:(lambda r:r)(__import__('functools').reduce(lambda r,i:r*(p-i)%P*inv(i+1)%P,range(k),1))*(-1)**k     # [t^k](1-t)^p
def co(m,n,A,B,C): return sum(binc(B,j)*binc(A,m-j)*binc(C,n-j) for j in range(min(m,n)+1))%P if min(m,n)>=0 else 0 # [x^m y^n](1-x)^A(1-xy)^B(1-y)^C
def res(K,x,o,a,b=None,gauge=None):       # residue of A(o) at s_{o1o2}=-a (and s_{o4o5}=-b)
    s=lambda i,j:x[K.ix['s',min(o[i-1],o[j-1]),max(o[i-1],o[j-1])]]
    if K.n==4: return s(1,2)*binc(s(2,3),a)*AYM(K,x,o,gauge)%P       # F = s int z^(s-1)(1-z)^t
    sw=(o[0],o[2],o[1],o[3],o[4])
    return (s(1,2)*s(3,4)*co(a,b-1,s(2,3),s(2,4),s(3,4)-1)*AYM(K,x,o,gauge)+s(1,3)*s(2,4)*co(a-1,b-1,s(2,3),s(2,4)-1,s(3,4))*AYM(K,x,sw,gauge))%P
def degree(f,m):                           # degree of a polynomial from values at 1..m; m means not polynomial of degree < m-1
    v=[f(l) for l in range(1,m+1)]; d=-1; 
    for k in range(m):
        if not any(v): return k-1
        v=[(q-p)%P for p,q in zip(v,v[1:])]
    return '>=%d'%(m-1)
if __name__=='__main__':
    K=Kin(4); 
    for a in (1,2,3):
        cut=[((1,2),a)]; x=rand(K.cons+[K.level(*c) for c in cut],K.D); out={}
        for kd in ('pp','all'):
            y=K.direction(cut,(1,2),kd); out[kd]=degree(lambda l:res(K,[(p+l*q)%P for p,q in zip(x,y)],(1,2,3,4),a),12)
        print('n=4 level',a,'degree',out)
    x=rand(K.cons+[K.level((1,2),1),K.level((2,3),1)],K.D); r1,r2=res(K,x,(1,2,3,4),1),res(K,x,(2,3,4,1),1); print('n=4 pairing (1,1):',r1==r2 or (r1+r2)%P==0)
    K=Kin(5)
    for a,b in ((1,1),(1,2),(2,1),(2,2),(3,2)):
        cut=[((1,2),a),((4,5),b)]; x=rand(K.cons+[K.level(*c) for c in cut],K.D); o=(1,2,3,4,5)
        out={(I,kd):degree(lambda l,y=K.direction(cut,I,kd):res(K,[(p+l*q)%P for p,q in zip(x,y)],o,a,b),12) for I in ((1,2),(4,5)) for kd in ('pp','all')}
        # gauge check: eps_3 -> p_3
        print('n=5 levels',(a,b),'degree',out,'nonzero',res(K,x,o,a,b)!=0)
    x=rand(K.cons,K.D); print('A_YM gauge check n=5 (0 expected):',AYM_g if (AYM_g:=AYM(K,[ (x[K.ix['s',min(k[1],k[2]),max(k[1],k[2])]]*h if k[0]=='p' and k[1]==3 else x[K.ix['p',k[2] if k[1]==3 else k[1],3]] if k[0]=='e' and 3 in k[1:] else x[i])%P for k,i in K.ix.items()],(1,2,3,4,5))) else 0)
    K=Kin(5); o=(1,2,3,4,5); q=(3,2,1,5,4)          # q: 12345 reversed, channels 23 and 45
    for a,d,b in ((1,1,1),(2,1,1),(2,2,3),(3,1,2)):   # u >= 1; u = 0 sits on the string's massless pole
        x=rand(K.cons+[K.level((1,2),a),K.level((2,3),d),K.level((4,5),b)],K.D); r1,r2=res(K,x,o,a,b),res(K,x,q,d,b)
        print('n=5 pairing a,d,b',(a,d,b),'u =',a+d-b,'equal up to sign:',r1==r2 or (r1+r2)%P==0,'nonzero',r1!=0)
