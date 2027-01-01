"""Does the Yang-Mills vertex of two on-shell legs reach all 8 polarisations of the third in D = 10? Usage: python check_span.py"""
import numpy as np
rng=np.random.default_rng(0);D=10
dot=lambda a,b:(a*b).sum()
def null():
    v=rng.normal(size=D)+1j*rng.normal(size=D);v[-1]=1j*np.sqrt((v[:-1]**2).sum());return v
a=null();b=null();r=null()
# make a.b=0 : rotate b=combination null & orth to a
c=null();# find x: b+x c+y a null and orth a
x=-dot(a,b)/dot(a,c);b2=b+x*c; # orth to a
d=null();d=d-c*dot(a,d)/dot(a,c)
# b2+t d null
A,B,C=dot(d,d),2*dot(b2,d),dot(b2,b2);t=(-B+np.sqrt(B*B-4*A*C))/2/A;b=b2+t*d
P=a+b;print(abs(dot(a,a)),abs(dot(b,b)),abs(dot(a,b)))
def pol(p):
    e=rng.normal(size=D)+1j*rng.normal(size=D);r=null();return e-r*dot(e,p)/dot(r,p)
J=[P]
for _ in range(20):
    e,f=pol(a),pol(b);J.append(2*dot(b,e)*f-2*dot(a,f)*e+(a-b)*dot(e,f))
s=np.linalg.svd(np.array(J),compute_uv=0);print('rank incl. P (need 9 = 8+1):',(s>1e-9*s[0]).sum())
