"""Growth of D_c(g) (numerical, CRITERION.md section 7). usage: growth.py exact M2 g1 g2 ... | saddle"""
import cmath
import sys
from flint import fmpq, fmpq_poly

def residue(n, g, m2):
    """Coefficients in x of the product form at level n."""
    y = fmpq_poly([1])
    for i in range(1, n + 1):
        y *= fmpq_poly([g/2 + i - fmpq(n + 1, 2), (n - 3*m2)/2])
    return y.coeffs()

def negative(y, d):
    """Spins with a negative coefficient."""
    n, out = len(y) - 1, []
    for j in range(n):
        s, w = fmpq(0), fmpq(1)
        for k in range((n - j)//2 + 1):
            s += y[j + 2*k]*w
            w *= fmpq((j + 2*k + 1)*(j + 2*k + 2), 4*(k + 1))/(j + k + d/2)
        if s < 0:
            out.append((n, j))
    return out

def exact(m2, g):
    """D_c to 0.02 from levels <= max(16, 5g+8), by bisection in exact arithmetic, with the binding (level, spin)."""
    Y = {n: residue(n, g, m2) for n in range(2, max(16, int(5*g) + 8) + 1)}
    lo, hi, levels, last = fmpq(1), 16*(g + 2), list(Y), []
    while hi - lo > fmpq(1, 50):
        d = fmpq(int((lo + hi)*50), 100)
        bad = [b for n in levels for b in negative(Y[n], d)]
        if bad:
            hi, last, levels = d, bad, sorted({n for n, _ in bad})
        else:
            lo = d
    return float(hi) + 1, last[:3]

def slope(z, N, y, D):
    return N*z*cmath.sqrt(1 + ((y + D)/(N*z))**2) + z - N*z/cmath.tanh(z) - D

def height(z, N, y, D):
    s = N*z*cmath.sqrt(1 + ((y + D)/(N*z))**2)
    return (s + (y + D)*cmath.log(N*z/(y + D + s)) + z - N*cmath.log(cmath.sinh(z)) - D*cmath.log(z)).real

def root(f, z):
    for _ in range(60):
        dz = f(z)*2e-6/(f(z + 1e-6) - f(z - 1e-6))
        z -= dz*min(1, .3/abs(dz)) if dz else 0
        if abs(dz) < 1e-12:
            return z
    raise ValueError

def balance(N, y, D, zr, zc):
    """(D, real saddle, complex saddle) where the two saddles have equal height, n=N g, j=y g, d=2D g."""
    def gap(D):
        nonlocal zr, zc
        zr, zc = root(lambda z: slope(z, N, y, D), zr), root(lambda z: slope(z, N, y, D), zc)
        if abs(zr.imag) > 1e-8 or zr.real < .1 or zc.imag < .5:
            raise ValueError
        return height(zr, N, y, D) - height(zc, N, y, D)
    for _ in range(40):
        v = gap(D)
        step = max(-.15, min(.15, -v*1e-5/(gap(D + 1e-5) - v)))
        D += step
        if abs(step) < 1e-9:
            return D, zr, zc
    raise ValueError

def saddle():
    at, step = (3.4, 1.7), .1
    best = balance(*at, 5.5, 3.52 + 0j, .797 + 1.993j)
    while step > 1e-4:
        for u, v in ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1), (1, -1), (-1, 1)):
            try:
                new = balance(at[0] + u*step, at[1] + v*step, *best)
            except ValueError:
                continue
            if new[0] < best[0] - 1e-12:
                at, best = (at[0] + u*step, at[1] + v*step), new
                break
        else:
            step /= 2
    print(f"predicted D_c/g -> {2*best[0]:.5f} at n/g = {at[0]:.3f}, j/g = {at[1]:.3f}; saddles {best[1]:.4f}, {best[2]:.4f}")

if __name__ == "__main__":
    if sys.argv[1] == "saddle":
        saddle()
    else:
        for g in sys.argv[3:]:
            print("m2", sys.argv[2], "g", g, "D_c %.2f, first negative (level, spin) %s" % exact(fmpq(int(sys.argv[2])), fmpq(int(g))), flush=True)
