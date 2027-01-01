"""Random reflection-closed sets of norm-2 classes of II_{10,2} mod 2 and mod 3. Usage: python closed.py"""
import random,numpy as np
from itertools import product
random.seed(5)
def run(p,trials):
    P=p**np.arange(12)
    X=np.array(list(product(range(p),repeat=12)),dtype=np.int8) if p==2 else np.stack([(np.arange(p**12)//p**i%p).astype(np.int8) for i in range(12)],1)
    if p==2: X=np.stack([(np.arange(2**12)>>i&1) for i in range(12)],1)
    q=sum(X[:,2*i].astype(int)*X[:,2*i+1] for i in range(6))%p
    R=X[q==1].astype(np.int64)
    idx=-np.ones(p**12,dtype=np.int64); idx[R@P]=np.arange(len(R))
    sw=np.array([1,0,3,2,5,4,7,6,9,8,11,10])
    best={}
    for t in range(trials):
        k=random.randint(4,14); gens=[random.randrange(len(R)) for _ in range(k)]
        if t%2:  # bias: generators inside the complement of a vector, or with fixed odd pairing
            w=X[random.randrange(1,len(X))].astype(np.int64); val=random.randrange(p)
            C=np.flatnonzero((R@w[sw])%p==val); gens=[int(random.choice(C)) for _ in range(k)]
        perms=[]
        for g in gens:
            r=R[g]; perms.append(idx[((R-np.outer(R@r[sw],r))%p)@P])
        S=np.zeros(len(R),bool); S[gens]=True; S[idx[(-R[gens]%p)@P]]=True; fr=np.flatnonzero(S)
        while len(fr):
            n=np.unique(np.concatenate([q_[fr] for q_ in perms])); n=n[~S[n]]; S[n]=True; fr=n
        d=int(S.sum()); best[d]=best.get(d,0)+1
    print('mod',p,'total',len(R),'closed-set sizes and densities:',[(d,round(d/len(R),4),c) for d,c in sorted(best.items())][-8:])
    print('  proper with density > 1/2:',[d for d in sorted(best) if len(R)/2<d<len(R)])
run(2,1500); run(3,24)
