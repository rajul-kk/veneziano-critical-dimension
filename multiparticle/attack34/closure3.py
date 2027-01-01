"""closure.py plus polarisation counting. Usage: closure2.py n L [seed e.g. 1,1;2,1]. Mandelstam degree across an edge of level a <= a+1; degree in all crossing products <= tot (the superstring's own values).
At t=-d each side has its total budget minus known zeros left; R vanishes there if no placement of the lone legs' eps factors fits both."""
import sys
from collections import defaultdict
src=open('closure.py').read().split('states={}')[0]; argv=sys.argv; sys.argv=argv[:3]; exec(src); sys.argv=argv
seeds={(x[0]=='z',tuple(sorted(map(int,x.lstrip('z').split(','))))) for x in argv[3].split(';')} if len(argv)>3 and argv[3] else set()  # prefix z: only trees with a middle edge
states={}; B={k:branches(k) for k in range(1,n-1)}
for i in range(1,n-2):
    if i>n-2-i: break
    for x in B[i]:
        for y in B[n-2-i]:
            for l in range(1,L+1): states.setdefault(canon(l,(0,0),(x,y)),(l,(0,0),(x,y)))
lev=lambda b:0 if b==0 else b[0]
@lru_cache(None)
def ek(l,A,B): return repr((l,)+tuple(sorted((tuple(sorted(A,key=repr)),tuple(sorted(B,key=repr))),key=repr)))
nl=lambda b:1 if b==0 else nl(b[1])+nl(b[2])
def tot(l,A,B):                      # all crossing products: l+1+min(l,m-1), m = legs on the smaller side (oscillator index count)
    m=min(nl(A[0])+nl(A[1]),nl(B[0])+nl(B[1])); return l+1+min(l,m-1)
@lru_cache(None)
def cost(A,B,C,D):                   # tree AB|CD against AD|BC: all minimal (cost in e, cost in e') of covering the lone legs with eps factors
    lone=[i for i,x in enumerate((A,B,C,D)) if x]; out=set()
    def go(r,x,y):
        if not r: out.add((x,y)); return
        go(r[1:],x+1,y); go(r[1:],x,y+1)
        for k in r[1:]:
            w={(0,1):(0,1),(2,3):(0,1),(0,3):(1,0),(1,2):(1,0),(0,2):(1,1),(1,3):(1,1)}[r[0],k]; go([z for z in r[1:] if z!=k],x+w[0],y+w[1])
    go(lone,0,0); return tuple(out)
ls4=lambda *b:cost(*(x==0 for x in b))
TOT={}; R={}                                  # per rooted edge: state, degree, {t: [(state, edge, cost)]}
for c,st in states.items():
    for l,(p,q),(r,s) in edges(*st):
        k=ek(l,(p,q),(r,s))
        if k in R: continue
        H=lev(p)+lev(q)+lev(r)+lev(s); z=defaultdict(list)
        for X,Y,f,cc in (((p,r),(q,s),lambda d:-d,ls4(p,q,s,r)),((p,s),(q,r),lambda d:l-H+d,ls4(p,q,r,s))):
            for d in range(max(0,H-l),L+1): z[f(d)].append((canon(d,X,Y),ek(d,X,Y),cc) if d else None)
        R[k]=(c,l+1,dict(z)); TOT[k]=tot(l,(p,q),(r,s))
mid=lambda st:any(0 not in A and 0 not in B or (A!=(0,0) and B!=(0,0)) for _,A,B in edges(*st))
zero={c for c,st in states.items() if any((f,tuple(sorted(e[0] for e in edges(*st)))) in seeds for f in ((False,True) if mid(st) else (False,)))}
pts={k:{t for t,v in z.items() if None in v} for k,(c,g,z) in R.items()}; ch=True
while ch:
    ch=False
    for k,(c,g,z) in R.items():
        if c in zero: continue
        for t,v in z.items():
            if t in pts[k]: continue
            for (c2,k2,cc) in (x for x in v if x):
                if c2 in zero or not any(x<=TOT[k]-len(pts[k]) and y<=TOT[k2]-len(pts[k2]) for x,y in cc): pts[k].add(t); ch=True; break
        if len(pts[k])>g: zero.add(c); ch=True
left=[c for c in states if c not in zero]; by=defaultdict(int); ls=lambda c:tuple(e[0] for e in edges(*states[c]))
for c in left: by[max(ls(c))]+=1
print('n',n,'L',L,'seeds',sorted(seeds),'states',len(states),'vanish',len(zero),'left by max level',dict(sorted(by.items())))
print('  lowest left:',[states[c] for c in sorted(left,key=lambda c:(max(ls(c)),ls(c)))[:8]],flush=True)
