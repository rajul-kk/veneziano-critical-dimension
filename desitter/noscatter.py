"""Checks for NOSCATTER.md, homogeneous three-axis vacuum universes: python -W ignore noscatter.py near|selfdual|search0|search1|search2"""
import sys, time
import numpy as np
from numba import njit
from scipy.integrate import DOP853
from scipy.optimize import root
A_=np.array(DOP853.A);B_=np.array(DOP853.B);E3=np.array(DOP853.E3);E5=np.array(DOP853.E5)
@njit
def ric(b):
    """Ricci eigenvalues of the left-invariant metric exp(2b) on S^3, sum b = 0."""
    A=np.exp(2*b);p=A[0]*A[1]*A[2];r=np.empty(3)
    for i in range(3): r[i]=2*(A[i]**2-(A[(i+1)%3]-A[(i+2)%3])**2)/p
    return r
@njit
def rhs(y):
    """beta'=u q, q'=w, u''=G u in conformal time, u = 1/size: regular at both infinities (u=0)."""
    b=y[:3];q=y[3:6];o=np.empty(11);u=y[9];A=np.exp(2*b);p=A[0]*A[1]*A[2];r=ric(b)
    G=u*u*(q@q)/2-r.sum()/6;s=2*q.sum();d=2*A*q;dr=np.empty(3)
    for i in range(3):
        j=(i+1)%3;k=(i+2)%3;dr[i]=4*(A[i]*d[i]-(A[j]-A[k])*(d[j]-d[k]))/p-r[i]*s
    m=dr.mean()
    for i in range(3): o[i]=u*q[i];o[3+i]=y[6+i];o[6+i]=G*q[i]-dr[i]+m
    o[9]=y[10];o[10]=G*u
    return o
@njit
def step(y,h):
    """One DOP853 step and its error estimate."""
    K=np.zeros((13,11));K[0]=rhs(y)
    for i in range(1,12):
        v=y.copy()
        for j in range(i): v+=h*A_[i,j]*K[j]
        K[i]=rhs(v)
    z=y.copy()
    for j in range(12): z+=h*B_[j]*K[j]
    K[12]=rhs(z)
    e=np.zeros(11);f=np.zeros(11)
    for j in range(13): e+=E5[j]*K[j];f+=E3[j]*K[j]
    a=0.;c=0.
    for i in range(11):
        sc=1e-14+1e-13*max(abs(y[i]),abs(z[i]));a+=(e[i]/sc)**2;c+=(f[i]/sc)**2
    return z,(0. if a==0 else abs(h)*a/np.sqrt((a+.01*c)*11))
@njit
def run(y):
    """integrate from throat to u=0; returns final state, conformal time (nan if singular)"""
    h=.01;t=0.
    for _ in range(4000):
        z,er=step(y,h)
        if not np.isfinite(er) or not np.isfinite(z).all(): 
            h*=.2
            if h<1e-9: break
            continue
        if er>1: h*=max(.2,.9*er**(-.125));continue
        if z[9]<=0:                      # land exactly on u=0
            d=h*y[9]/(y[9]-z[9])
            for _ in range(30):
                z,_e=step(y,d);c=z[9]/z[10];d-=c
                if abs(c)<1e-15: break
            return z,t+d
        y=z;t+=h;h*=min(5.,.9*max(er,1e-10)**(-.125))
        if np.abs(y[:3]).max()>6 or y[9]>1e3 or t>30: break
    return y*np.nan,np.nan
e1=np.array([1,1,-2])/6**.5; e2=np.array([1,-1,0])/2**.5
@njit
def init(b,p):
    """State at the moment u'=0 with shape b and shear b'=p."""
    r=ric(b);d=r.sum()-p@p
    if d<=1e-6: return np.full(11,np.nan)
    u=np.sqrt(6/d);y=np.empty(11);y[:3]=b;y[3:6]=p/u;y[6:9]=-(r-r.mean())/u;y[9]=u;y[10]=0
    return y


def cotton(b):
    """Cotton eigenvalues; w = +-cotton is the self-dual case."""
    A = np.exp(2*b); l = 2*A; m = l.sum()/2 - l; r = ric(b)
    return np.array([-(m[(i+1)%3]+m[(i+2)%3])*r[i] + m[(i+1)%3]*r[(i+2)%3] + m[(i+2)%3]*r[(i+1)%3] for i in range(3)])


def mismatch(b, p):
    """(beta+ - beta-, (w+ + w-)/8); zero means no scattering."""
    x, _ = run(init(b, p)); y, _ = run(init(b, -p)); return np.r_[x[:3]-y[:3], (x[6:9]+y[6:9])/8]


def leftover(e, al, th):
    """Smallest mismatch/e^5 near shape and shear parallel along direction al, mixing angle th."""
    n, m = np.cos(al)*e1+np.sin(al)*e2, np.cos(al)*e2-np.sin(al)*e1; c, s = np.cos(th), np.sin(th)
    f = lambda d: mismatch(e*c*n-s*d*m, e*s*n+c*d*m)/e**5
    d, h = 0., 1e-4*e
    for _ in range(8):
        r, j = f(d), (f(d+h)-f(d-h))/(2*h); k = -(j@r)/(j@j); d += k
        if abs(k) < 1e-9*e: break
    return np.linalg.norm(f(d))


def near():
    b, q = np.array([1, .3, -1.3]), np.array([-.4, 1.1, -.7])
    print('two equal axes:', np.abs(mismatch(.1*np.array([1, 1, -2.]), .3*np.array([-1, -1, 2.]))).max())
    assert np.abs(mismatch(.1*np.array([1, 1, -2.]), .3*np.array([-1, -1, 2.]))).max() < 1e-12
    for e in (.04, .02): print('generic, mismatch/e^3 at', e, np.round(mismatch(e*b, e*q)/e**3*np.r_[1, 1, 1, 8, 8, 8], 2))
    for e in (.1, .05):
        v = [leftover(e, al, th)/abs(np.sin(3*al)) for th in np.linspace(0, np.pi/2, 13) for al in (.04, .2, np.pi/6, .8, 1.)]
        print('shape || shear, smallest leftover/(e^5 |sin 3al|) at', e, np.round(min(v), 3), 'largest', np.round(max(v), 1)); assert min(v) > .1


def selfdual():
    for E in (.8, 1.3):                      # exact Taub-NUT-de Sitter of hep-th/0407087 (4.6)
        c = cotton(np.array([2, -1, -1])*np.log(E)/6); assert np.isclose(c[0]-c[1], -12*E*(E-1), rtol=1e-12)
    for s in (1, -1):
        for e in (.02, .01, .005):
            b = e*np.array([1, .3, -1.3]); r = ric(b); w = s*cotton(b)
            y, _ = step(np.r_[b, r-r.mean(), w, 0, 1.], 1e-3); y, _ = run(y); m = np.r_[y[:3]-b, (y[6:9]+w)/8]/e**4
            print('self-dual sign', s, 'mismatch/e^4 at', e, np.round(m)); assert np.abs(m).max() > 1e4


def search(n, seconds=40):
    """Solutions on the plane shape x e1, shear y e2, whose two infinities agree after turning the axes by n."""
    c = [[0, 1, 2], [1, 2, 0], [2, 0, 1]][n]; f = [2, 0, 1][n]; j = (f+1) % 3; rng = np.random.default_rng(5); sols = []; t0 = time.time()
    def full(z):
        y = init(z[0]*e1, z[1]*e2)
        if np.isnan(y[0]): return None
        a, t = run(y); B, W = a[:3], a[6:9]
        return None if np.isnan(t) else (np.r_[B-B[[1, 0, 2]][c], (W+W[[1, 0, 2]][c])/8], t, a)
    def F(z): r = full(z); return np.array([9., 9.]) if r is None else np.array([r[0][j], r[0][3+f]])
    while time.time()-t0 < seconds:
        z = np.array([rng.uniform(-.9, .9), rng.uniform(0, 2.4)])
        if full(z) is None: continue
        z = root(F, z, tol=1e-13).x; r = full(z)
        if r and np.abs(r[0]).max() < 1e-9 and np.linalg.norm(z) > .1 and abs(z[1]) > .1 and abs(r[2][6+j]) > 1e-3 and not any(abs(r[1]-s[1]) < 1e-5 for s in sols): sols.append((z, r[1], r[2]))
    for z, t, a in sorted(sols, key=lambda s: s[1]): print('turn', n, 'x, y', np.round(z, 8), 'half time %.4f' % t, 'beta+', np.round(a[:3], 4), 'w+', np.round(a[6:9], 3))
    print('turn', n, ':', len(sols), 'different three-axis solutions without scattering'); assert len(sols) >= 5


if __name__ == '__main__':
    for a in sys.argv[1:] or ['near', 'selfdual', 'search0']: search(int(a[-1])) if a.startswith('search') else globals()[a]()
