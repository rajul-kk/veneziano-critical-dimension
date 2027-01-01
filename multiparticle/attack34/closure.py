"""Zero counting for the homogeneous problem. Usage: closure.py n L [shift].  State = internal cubic tree with edge levels 1..L.
A maximal residue with edge level a has degree <= a+shift in the flip variable t, and vanishes at t=-d (u=a+d-H>=0) whenever the flipped tree at level d vanishes."""
import sys, itertools
from collections import defaultdict
n,L=int(sys.argv[1]),int(sys.argv[2]); sh=int(sys.argv[3]) if len(sys.argv)>3 else 1
seed=int(sys.argv[4]) if len(sys.argv)>4 else 0   # assume zero: all states with max level <= seed
# tree as nested structure rooted at an edge: a branch is 0 (leaf) or (level,b1,b2) sorted
from functools import lru_cache
br=lambda l,x,y:(l,)+tuple(sorted((x,y),key=repr))
def edges(l,A,B):                    # all rootings of the tree with root edge level l and branch pairs A,B
    out=[]
    def go(l,A,B):
        out.append((l,A,B))
        for i in (0,1):
            if B[i]!=0: go(B[i][0],(br(l,*A),B[1-i]),B[i][1:])
    go(l,A,B)
    for i in (0,1):
        if A[i]!=0: 
            def g2(l2,A2,B2): go(l2,A2,B2)
            g2(A[i][0],(br(l,*B),A[1-i]),A[i][1:])
    return out
@lru_cache(None)
def canon(l,A,B): return min(((repr((l,)+tuple(sorted((tuple(sorted(a,key=repr)),tuple(sorted(b,key=repr))),key=repr))),l,a,b) for l,a,b in edges(l,A,B)),key=lambda x:x[0])[0]
def branches(k):                     # branches with k leaves
    if k==1: return [0]
    r=set()
    for i in range(1,k//2+1):
        for x in branches(i):
            for y in branches(k-i):
                for l in range(1,L+1): r.add(br(l,x,y))
    return list(r)
states={}
B={k:branches(k) for k in range(1,n-1)}
for i in range(1,n-2):               # root at an ear: legs 1,1 | i, n-2-i
    if i>n-2-i: break
    for x in B[i]:
        for y in B[n-2-i]:
            for l in range(1,L+1): states.setdefault(canon(l,(0,0),(x,y)),(l,(0,0),(x,y)))
print('n',n,'L',L,'shift',sh,'states',len(states),flush=True)
lev=lambda b:0 if b==0 else b[0]
rules={}
for c,st in states.items():
    rs=[]
    for l,(p,q),(r,s) in edges(*st):
        H=lev(p)+lev(q)+lev(r)+lev(s); z=defaultdict(list)
        for A,B_,f in (((p,r),(q,s),lambda d:-d),((p,s),(q,r),lambda d:l-H+d)):
            for d in range(max(0,H-l),L+1): z[f(d)].append(canon(d,A,B_) if d else None)
        rs.append((l+sh,list(z.values())))
    rules[c]=rs
def levs(st): return tuple(e[0] for e in edges(*st))
zero={c for c in states if max(levs(states[c]))<=seed}
while True:
    new=[c for c in states if c not in zero and any(sum(any(k is None or k in zero for k in v) for v in z)>deg for deg,z in rules[c])]
    if not new: break
    zero.update(new)
left=[c for c in states if c not in zero]
print('seed',seed,'vanish',len(zero),'left',len(left))
by=defaultdict(int)
for c in left: by[max(levs(states[c]))]+=1
print('left by max level',dict(by)); print([ (states[c]) for c in left[:12]])
