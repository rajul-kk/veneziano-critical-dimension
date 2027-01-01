"""n=6, all levels: assume every tree with middle (three-particle) level < N vanishes for all end levels; prove it at middle level N.
Z(a,N,c) = tree with a middle edge, S(a,b,c) = snowflake. Grid a,c<=N suffices: for an end level c>N>=3 the end flip alone gives 2c>=c+2 zeros."""
import numpy as np, sys
def step(N):
    r=np.arange(N+1)
    def S(x,y,z):                                  # zeros of S from zigzags with middle level < N, flipping the largest edge
        m=np.maximum(np.maximum(x,y),z); h=x+y+z-2*m
        return 2*np.clip(N-np.maximum(h,0),0,None)-(h==0)>=m+2
    a,c,d=np.meshgrid(r,r,r[:-1],indexing='ij'); m0=np.maximum(0,a+c-N); ok=d>=m0
    good=S(a,d,c)|(d==0)
    # t=-d from S(a,d,c); u=-d, i.e. t=N-a-c+d, from Z(a,d,c); overlap only at t=u=0
    cnt=(ok&good).sum(2)+ok.sum(2)-(a+c==N)[:,:,0]
    Z=cnt>=N+2; Z[0,:]=Z[:,0]=True; Z=Z|Z.T
    while True:
        n0=Z.sum()
        for A in range(1,N+1):                     # end flip of a: d>=max(0,N-a), both channels; t+u=A-N, overlap only if A==N, d=0
            lo=N-A; k=2*Z[lo:,:].sum(0)-(A==N)     # A itself may be unknown: counted only if already zero
            Z[A,:]|=k>=A+2
        Z=Z|Z.T
        if Z.sum()==n0: break
    return (~Z).sum(), [tuple(x) for x in np.argwhere(~Z)[:6]]
bad={N:step(N) for N in range(2,int(sys.argv[1])+1)}
print('middle levels N where the step fails by zero counting alone:',{k:v for k,v in bad.items() if v[0]} or 'none','| checked 2 ..',sys.argv[1])
