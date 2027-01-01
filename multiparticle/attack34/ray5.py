"""Is M4 true for the string along EVERY ray? n=5, F on orderings (1,2,3,4,5),(1,2,4,3,5): size of z^{s12}F for several directions c_3,c_4 (order-one shifts e3,e4 fixed)."""
import numpy as np, cmath
from scipy.special import loggamma as lg
s34,s35,s45=.31,.42,.57; s12=s34+s35+s45; N0=2**11
def h(a,b,c,d,e):
    """3F2(a,b,c;d,e;1) by direct summation and Richardson in the known tail powers."""
    ex=d+e-a-b-c; k=np.arange(N0*2**6); r=(a+k)*(b+k)*(c+k)/((d+k)*(e+k)*(1+k)); S=np.cumsum(np.concatenate([[1],np.cumprod(r)[:-1]]))
    T=[S[N0*2**i-1] for i in range(7)]
    for j in range(6): q=2**(ex+j); T=[(q*T[i+1]-T[i])/(q-1) for i in range(len(T)-1)]
    return T[0]
B=lambda a,b:np.exp(lg(a)+lg(b)-lg(a+b))
def F(z,c3,c4,e3=.13,e4=-.27):
    s23,s24=complex(z*c3+e3),complex(z*c4+e4)
    def row(x,z1,u,v):
        y=s34; t=x+y+z1
        return (x*v*B(x,y+1)*B(t+1,v)*h(-u,x,t+1,x+y+1,t+v+1), z1*u*B(x+1,y+1)*B(t+1,v+1)*h(1-u,x+1,t+1,x+y+2,t+v+2))
    a,b=row(s23,s24,s35,s45),row(s24,s23,s45,s35); return np.array([[a[0],a[1]],[b[1],b[0]]])
def det(z,c3,c4,e3=.13,e4=-.27):
    s23,s24=complex(z*c3+e3),complex(z*c4+e4); s13,s14=-s23-s34-s35,-s24-s34-s45; s25,s15=-s12-s23-s24,s34+s23+s24
    return np.exp(sum(lg(1+q+0j) for q in (s23,s24,s34,s35,s45,s12,s15))-sum(lg(1-q+0j) for q in (s13,s14,s25)))
if __name__=='__main__':
    for nm,c3,c4,args in (('c=(1,.6)',1,.6,(0,.8,1.5,2,2.5,2.9,3.05)),('c=(1,-.4)',1,-.4,(0,.4,.8,1.2,1.57,2,2.6,3)),('c=(1,-2.5)',1,-2.5,(0,.4,.8,1.2,1.57,2,2.6,3)),('c=(e^{.5i},e^{-.5i})',cmath.exp(.5j),cmath.exp(-.5j),(0,1,2,2.5,3.14)),('c=(e^{1.2i},e^{-1.2i})',cmath.exp(1.2j),cmath.exp(-1.2j),(0,1,1.8,2.2,2.6,3.14))):
        for a in args:
            r=[];d=[]
            for R in (20,40,80):
                z=R*cmath.exp(1j*a); A=F(z,c3,c4); r.append('%.3g'%(abs(A*z**s12).max())); d.append('%.0e'%abs(np.linalg.det(A)/det(z,c3,c4)-1))
            print('%-24s arg %.2f |z^s12 F| at |z|=20,40,80:'%(nm,a),*r,' det check',*d,flush=True)
