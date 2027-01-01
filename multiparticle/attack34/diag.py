import mpmath as mp, random
from detF import *
random.seed(1)
[random.randint(5,60) for _ in range(20)]
for _ in range(3):
    s=full(5,{k:mp.mpf(random.choice([-1,1])*random.randint(1,12))/101 for k in ((1,2),(1,3),(2,3),(2,4),(3,4))})
    print({k:int(mp.nint(v*101)) for k,v in s.items()},'s123',mp.nstr(S(s,(1,2,3))*101,5))
random.seed(7); bad=0
for _ in range(60):
    s=full(5,{k:mp.mpf(random.choice([-1,1])*random.randint(1,1200))/10007 for k in ((1,2),(1,3),(2,3),(2,4),(3,4))})
    f=lambda x:mp.sin(mp.pi*x)/mp.pi
    R=F5(s,4)*KLT(s,lambda x:x)**-1*F5({k:-v for k,v in s.items()},5).T*KLT(s,f)
    bad+=mp.norm(R-mp.eye(2))>1e-8
print('generic draws failing twisted period relation:',bad,'of 60')
