"""Flat exponential quintessence V~exp(-lam*phi) vs DESI DR2 BAO + compressed CMB + supernovae. usage: quintessence.py PP|U3|DY5|DOV|none"""
import sys
from pathlib import Path
import numpy as np
from numba import njit
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

C = 299792.458
OG = 2.4728e-5  # photon omega at T=2.7255 K
NU = 0.22711*3.044/3  # one neutrino species over photons
D = Path(__file__).parent/"data"
NZ = np.linspace(np.log(1e-5), 0, 3001)


@njit(cache=True)
def rad(a, h2):
    """Photons, two massless and one 0.06 eV neutrino: (rho, rho+p) over rho_crit0."""
    x = (0.3173*358.0*a)**1.83
    f = (1 + x)**(1/1.83)
    r = OG/h2/a**4
    return r*(1 + NU*(2 + f)), r*(4/3*(1 + 2*NU) + NU*f*(4 - x/(1 + x))/3)


@njit(cache=True)
def rhs(n, y, p, lam, Ocb, h2, V0):
    a = np.exp(n)
    r, rp = rad(a, h2)
    m = Ocb/a**3
    V = V0*np.exp(-lam*y)
    E2 = (m + r + V)/(1 - p*p/6)
    return p, -(3 - 0.5*p*p - 1.5*(m + rp)/E2)*p + 3*lam*V/E2, E2


@njit(cache=True)
def solve(lam, Ocb, h2, V0, N):
    """E(N)=H/H0 for a field frozen at early times."""
    E = np.empty(N.size)
    y = p = 0.0
    dn = N[1] - N[0]
    for i in range(N.size):
        k1, l1, E2 = rhs(N[i], y, p, lam, Ocb, h2, V0)
        E[i] = np.sqrt(E2)
        k2, l2, _ = rhs(N[i] + dn/2, y + dn/2*k1, p + dn/2*l1, lam, Ocb, h2, V0)
        k3, l3, _ = rhs(N[i] + dn/2, y + dn/2*k2, p + dn/2*l2, lam, Ocb, h2, V0)
        k4, l4, _ = rhs(N[i] + dn, y + dn*k3, p + dn*l3, lam, Ocb, h2, V0)
        y += dn/6*(k1 + 2*k2 + 2*k3 + k4)
        p += dn/6*(l1 + 2*l2 + 2*l3 + l4)
    return E


def cumtrapz(f, dx):
    return np.concatenate([[0], np.cumsum((f[1:] + f[:-1])/2)*dx])


def background(lam, h, ocb):
    """E and comoving distance on NZ, with V0 shot so that E(today)=1."""
    h2 = h*h
    Ocb = ocb/h2
    V = 1 - Ocb - rad(1.0, h2)[0]
    if lam > 0:
        def f(v):
            return solve(lam, Ocb, h2, v, NZ)[-1] - 1
        V0, V = V, V*(1 + 0.2*lam**2)
        f0, f1 = f(V0), f(V)
        for _ in range(12):
            if abs(f1) < 1e-10 or f1 == f0:
                break
            V0, V, f0 = V, V - f1*(V - V0)/(f1 - f0), f1
            f1 = f(V)
    E = solve(lam, Ocb, h2, V, NZ)
    chi = cumtrapz(np.exp(-NZ)/E, NZ[1] - NZ[0])
    return E, (chi[-1] - chi)*C/(100*h)


def theta(chi, ob, ocb):
    """Acoustic scale r_s(z*)/D_M(z*) with the Hu-Sugiyama z*."""
    zs = 1048*(1 + 0.00124*ob**-0.738)*(1 + 0.0783*ob**-0.238/(1 + 39.5*ob**0.763)*ocb**(0.560/(1 + 21.1*ob**1.81)))
    a = np.linspace(1e-9, 1/(1 + zs), 4000)
    H = 100*np.sqrt(ocb/a**3 + rad(a, 1.0)[0])
    f = C/np.sqrt(3*(1 + 0.75*ob/OG*a))/(a*a*H)
    return cumtrapz(f, a[1] - a[0])[-1]/np.interp(-np.log(1 + zs), NZ, chi)


CAL = 0.0104110/theta(background(0.0, 0.6736, 0.14237)[1], 0.02237, 0.14237)  # Planck 2018 base-LCDM means
BAO = [r.split() for r in open(D/"desi_gaussian_bao_ALL_GCcomb_mean.txt") if r[0] != "#"]
BI = np.linalg.inv(np.loadtxt(D/"desi_gaussian_bao_ALL_GCcomb_cov.txt"))
# (theta*, omega_b, omega_bc) prior: DESI DR2 paper II (arXiv:2503.14738), eqs. A1-A2
CI = np.linalg.inv(1e-9*np.array([[.006621, .12444, -1.1929], [.12444, 21.344, -94.001], [-1.1929, -94.001, 1488.4]]))


def load_sn(name):
    """(zHD, zHEL, magnitude, inverse covariance)."""
    if name == "PP":
        r = np.array([[float(x.split()[i]) for i in (2, 6, 8)] for x in open(D/"pp.dat").readlines()[1:]])
        c = np.loadtxt(D/"pp.cov", skiprows=1).reshape(len(r), -1)
        k = r[:, 0] > 0.01
        return *r[k].T, np.linalg.inv(c[np.ix_(k, k)])
    if name == "U3":
        r = np.genfromtxt(D/"lcparam_full.txt", usecols=(1, 2, 4))
        return *r.T, np.linalg.inv(np.loadtxt(D/"mag_covmat.txt", skiprows=1).reshape(22, 22))
    if name == "DY5":
        r = np.genfromtxt(D/"DES-SN5YR_HD.csv", delimiter=",", skip_header=1, usecols=(3, 4, 5, 6))
        c = np.loadtxt(D/"covsys_000.txt", skiprows=1).reshape(len(r), -1)
        return *r[:, :3].T, np.linalg.inv(c + np.diag(r[:, 3]**2))
    r = np.genfromtxt(D/"DES-Dovekie_HD.csv", delimiter=",", skip_header=1, usecols=(2, 3, 4))
    q = np.load(D/"covtot_inv_000.npz")
    n = int(q["nsn"][0])
    assert n == len(r)
    m = np.zeros((n, n))
    m[np.triu_indices(n)] = q["cov"]
    return *r.T, m + np.triu(m, 1).T


def chi2(p, lam, sn):
    """Total chi2 at p=(h, 10*omega_cb, 100*omega_b), SN offset marginalised."""
    h, ocb, ob = p[0], p[1]/10, p[2]/100
    if not (0.4 < h < 1 and 0.1 < ocb < 0.2 and 0.02 < ob < 0.025):
        return 1e6
    E, chi = background(lam, h, ocb)
    if not np.isfinite(E).all():
        return 1e6
    rd = 147.05*(ob/0.02236)**-0.13*(ocb/0.1432)**-0.23
    r = []
    for z, val, q in BAO:
        z = float(z)
        n = -np.log1p(z)
        dm, dh = np.interp(n, NZ, chi), C/(100*h*np.interp(n, NZ, E))
        r.append({"DM": dm, "DH": dh, "DV": (z*dm*dm*dh)**(1/3)}[q[:2]]/rd - float(val))
    t = np.array([CAL*theta(chi, ob, ocb), ob, ocb]) - [0.01041, 0.02223, 0.14208]
    out = np.array(r) @ BI @ r + t @ CI @ t
    if sn:
        z, zh, m, W = sn
        d = m - 5*np.log10((1 + zh)*np.interp(-np.log1p(z), NZ, chi))
        w = W @ d
        out += d @ w - w.sum()**2/W.sum()
    return out


if __name__ == "__main__":
    name = sys.argv[1]
    sn = None if name == "none" else load_sn(name)
    lams = np.array([0, .2, .4, .5, .6, .7, .8, .9, 1.0, 1.1, 1.2, 1.3, 2**.5, 1.55, 3**.5])
    x, c = np.array([0.68, 1.42, 2.23]), []
    for lam in lams:
        simplex = x + np.vstack([np.zeros(3), 0.01*np.eye(3)])
        r = minimize(chi2, x, args=(lam, sn), method="Nelder-Mead", options=dict(xatol=1e-5, fatol=1e-3, initial_simplex=simplex))
        x = r.x
        c.append(r.fun)
        if lam in (0, .7):
            print(f"{name} lam={lam} h={x[0]:.4f} omega_cb={x[1]/10:.5f} omega_b={x[2]/100:.5f} chi2={r.fun:.2f}")
    g = np.linspace(0, 3**.5, 2000)
    f = CubicSpline(lams, c)(g)
    best = f.min()
    ok = g[f < best + 1]
    cdf = np.cumsum(np.exp(-(f - best)/2))
    print(f"{name} best lam={g[f.argmin()]:.3f} [{ok[0]:.3f},{ok[-1]:.3f}] dchi2(0)={c[0]-best:.2f} "
          f"dchi2(sqrt2)={c[12]-best:.2f} 95%UL={g[np.searchsorted(cdf, .95*cdf[-1])]:.3f}")
    print(name, "profile", np.round(np.array(c) - best, 2).tolist())
