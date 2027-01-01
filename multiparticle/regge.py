"""Regge limits of the four- and five-point amplitudes (Theorems 10 and 11): python regge.py four|five"""
import sys
import mpmath as mp
import numpy as np


def four():
    """Residue sum at fixed t, and A against its two leading powers (Yt = m^2 - t, Ys = m^2 - s)."""
    mp.mp.dps = 25
    G = mp.gamma

    def A(Ys, Yt, r):
        return G(Ys)*G(Yt)/G(Ys+Yt)*mp.hyp3f2(Ys, Yt, r, Ys+Yt, 1+r, 1)
    for r, Yt in ((mp.mpf(1)/2, mp.mpf('2.3')), (1, mp.mpf('1.7')), (1, mp.mpf('0.4')), (mp.mpf(1)/2, mp.mpf('-0.6'))):
        for Ys in (100, 1000, 10000):
            lead = G(Yt)*G(1-Yt)*G(1+r)*mp.rgamma(1+r-Yt)*mp.mpf(Ys)**(-Yt)
            fixed = r/((Yt-1)*Ys)
            a = A(Ys, Yt, r)
            print(f'r={float(r)} Yt={float(Yt)} Ys={Ys}: A={mp.nstr(a, 8)}  trajectory={mp.nstr(lead, 5)}  1/Ys term={mp.nstr(fixed, 5)}  A/sum={mp.nstr(a/(lead+fixed), 8)}')
    r, Yt = mp.mpf(1)/2, mp.mpf('5.3')
    s = mp.nsum(lambda n: mp.rf(1-Yt+r, n)/mp.rf(1+r, n), [0, mp.inf])
    print('sum of residues', mp.nstr(s, 12), ' r/(Yt-1) =', mp.nstr(r/(Yt-1), 12))


def nodes(h, top):
    """tanh-sinh nodes on (0,1): t, 1-t and weights for dt/(t(1-t))."""
    x = np.arange(-top, top + h/2, h)
    s = np.pi*np.sinh(x)
    return 1/(1+np.exp(-s)), 1/(1+np.exp(s)), h*np.pi*np.cosh(x)


@np.errstate(divide='ignore', invalid='ignore')
def five(r=1.0, Y14=1.3, Y35=1.6, eta=(1.0, 0.7)):
    """A_5 at Y24 = L eta1, Y25 = L eta2 against the Regge formula, for Y13 in (0,1) and in (-1,0)."""
    v, v1, wv = nodes(.08, 3.3)
    y, y1, wy = nodes(.05, 3.6)
    e, e1, we = nodes(.08, 3.0)
    V, Y = np.meshgrid(v, y)
    V1, Yb = np.meshgrid(v1, y1)
    for Y13 in (0.5, -0.5):
        for L in (1e2, 1e3, 1e4, 1e5):
            tot = pred = 0
            for ep, b, w0 in zip(e, e1, we):
                if b < 1e-12:
                    continue
                mu = r*(1-ep**2)**(r-1)*2*ep*w0*ep*b      # weight in w, with dw = -2 ep d(ep)
                den = V1 + ep*V                            # 1 - b v
                a24, a25 = ep**2*V1/den, ep**3*V/den
                l24 = np.log(Yb) - np.log(Yb + Y*a24)      # u24 = (1-y)/(1-y+y a24)
                d0 = V1 + ep**2*V                          # 1 - w v
                l25 = np.log1p(-Y*ep**3*V/(Yb*(b + V*b*(b*b - 3*b + 1)) + ep*d0))
                near = Y > .5                              # there u25 may vanish: use the ratio
                l25[near] = (np.log(Yb*(b*V1 + V*ep) + ep*V1) - np.log(Yb*(b + V*b*(b*b - 3*b + 1)) + ep*d0))[near]
                l35 = np.log(V1) + np.log(Yb + ep*Y) - np.log(Yb*(b*V1 + V*ep**2) + ep*V1)
                F = np.exp(L*eta[0]*l24 + L*eta[1]*l25 + Y35*l35)
                F0 = np.exp(Y35*(np.log(V1) - np.log(d0)))
                if Y13 < 0:       # continuation below the pole: subtract the value at y = 0, dy/(y(1-y)) y^Y13
                    F = F - F0*Yb
                tot += mu*((wy*y**Y13) @ F @ (wv*v**Y14))
                pred += mu*((np.exp(Y35*(np.log(v1) - np.log(v1 + ep**2*v)))*(a24[0]*eta[0] + a25[0]*eta[1])**(-Y13)) @ (wv*v**Y14))
                if Y13 < 0:       # int_0^1 dy y^(Y13-1) continued
                    tot += mu*(np.exp(Y35*(np.log(v1) - np.log(v1 + ep**2*v))) @ (wv*v**Y14))/Y13
            pred *= float(mp.gamma(Y13))*L**(-Y13)
            print(f'Y13={Y13} L={L:.0e}: A5={tot:.8g}  Regge={pred:.8g}  ratio={tot/pred:.6f}')


if __name__ == '__main__':
    {'four': four, 'five': five}[sys.argv[1]]()
