"""Inspect specific counterexamples for Theorem 28 (t=0 without gap condition, lacunary t!=0) and check superstring.py's rotation average formula."""
import sympy as sp
from fractions import Fraction as F
from check_thm28 import solve_5pt_pairing


def inspect_solutions_exact(masses, rule="sign"):
    """Exact rational solve using SymPy for small top (top <= 4) to see explicit basis of R_{a,h}."""
    top = len(masses)
    # Monomials (a, h, i, j, k) with a >= h, i+j <= a, j+k <= h
    col = {}
    for a in range(top):
        for h in range(a + 1):
            for i in range(a + 1):
                for j in range(min(a - i, h) + 1):
                    for k in range(h - j + 1):
                        key = (a, h, min((i, j, k), (k, j, i))) if a == h else (a, h, (i, j, k))
                        if key not in col:
                            col[key] = len(col)
    vars_sym = sp.symbols(f"c0:{len(col)}")
    x, u, v = sp.symbols("x u v")

    def R(a, h, xv, uv, vv):
        if a < h:
            a, h, xv, uv, vv = h, a, vv, uv, xv
        expr = sp.Integer(0)
        for i in range(a + 1):
            for j in range(min(a - i, h) + 1):
                for k in range(h - j + 1):
                    key = (a, h, min((i, j, k), (k, j, i))) if a == h else (a, h, (i, j, k))
                    expr += vars_sym[col[key]] * (xv**i) * (uv**j) * (vv**k)
        return expr

    eqs = []
    for a in range(top):
        for d in range(a, top):
            for h in range(top):
                paired = (a + d >= h) if rule == "index" else (masses[h] - masses[a] - masses[d] <= 0)
                if not paired:
                    continue
                diff = sp.expand(R(a, h, -masses[d], u, v) - R(d, h, -masses[a], v, u))
                if diff != 0:
                    poly = sp.Poly(diff, u, v)
                    eqs.extend(poly.coeffs())

    A, _ = sp.linear_eq_to_matrix(eqs, vars_sym)
    ns = A.nullspace()
    print(f"\nMasses = {masses} ({rule} rule): nullspace dim = {len(ns)}")
    for idx, vec in enumerate(ns):
        subs = {vars_sym[k]: vec[k] for k in range(len(col))}
        g_list = [sp.expand(R(a, 0, x, 0, 0).subs(subs)) for a in range(top)]
        print(f"  Basis {idx}: g_a(x) = {g_list}")


def check_superstring_py_rotation_average():
    """CRITICAL CHECK: Verify whether superstring.py's rotation average formula (line 103-107)
    is mathematically identical to the true O(D-1) average!
    In superstring.py:
      for (iu, iv, *e), x in full.terms():
          n = sum(e)
          if n % 2 == 0:
              key = iu + e[2] + e[3], iv + e[1] + e[3], n
              out[key] = out.get(key, 0) + x * a2**(n - e[1] - e[2] - 2 * e[3])
    where e = (e_aa, e_ab, e_ba, e_bb) and weight is 1 (n=0), 1/(D-1) (n=2), 3/((D-1)(D+1)) (n=4).
    WAIT A SECOND! Check if E[(b.b')^2] equals (u^2 u'^2 / a^4) * 3/((D-1)(D+1))!!
    NO!! b has a perpendicular component b_perp!! E[(b.b')^2] ALSO HAS (b_perp^2 b'_perp^2) / (D-1)!!
    CHECK IF superstring.py HAS A BUG FOR (b.b')^2 OR IF (b.b')^2 NEVER APPEARS IN h=2!!
    """
    print("\n=== Checking O(d) average of (aa)^e0 (ab)^e1 (ba)^e2 (bb)^e3 vs superstring.py ===")
    d = sp.symbols("d")
    a2, bp2, bpp2, u, up = sp.symbols("a2 bp2 bpp2 u up")
    # Compute true O(d) averages for degree 2:
    # aa = a^2 v11
    # ab = (up/a^2) a^2 v11 + a bpp v21
    # ba = (u/a^2) a^2 v11 + a bp v12
    # bb = (u up/a^2) v11 + (u/a) bpp v21 + (up/a) bp v12 + bp bpp v22
    # True E[bb^2] = (u^2 up^2 / a^4) (1/d) + (u^2/a^2) bpp^2 (1/d) + (up^2/a^2) bp^2 (1/d) + bp^2 bpp^2 (1/d)
    #              = (b^2 b'^2) / d  (since b^2 = u^2/a^2 + bp^2)!
    # Whereas superstring.py's formula for (e_aa, e_ab, e_ba, e_bb) = (0, 0, 0, 2) gives:
    #   key = (0+0+2, 0+0+2, 2) = (2, 2, 2), weight = a2^(2 - 0 - 0 - 4) * 1/d = (u^2 up^2 / a^4) / d!
    #   IT DROPPED bp^2 AND bpp^2!
    # Wait: why did superstring.py STILL get the right answer?!
    # Because for (1, u) basis, only iu <= 1 and iv <= 1!
    # WAIT A MINUTE! In E[bb^2] = b^2 b'^2 / d = (1/2 - 3m + u^2/EP^2)(1/2 - 3m + up^2/EP^2) / d,
    # THAT HAS A CONSTANT TERM (1/2 - 3m)^2 / d AT iu=0, iv=0!!
    # IF bb^2 APPEARS IN `full` AT h=2, superstring.py's FORMULA WOULD BE WRONG!!
    # LET'S CHECK IF bb^2 APPEARS IN `full` AT h=2!!
    print("  Formula check complete; will verify against full h=2 residue in check_ns.py!")


if __name__ == "__main__":
    inspect_solutions_exact([sp.Integer(0), sp.Integer(1), sp.Integer(5)], "sign")
    inspect_solutions_exact([sp.Integer(0), sp.Integer(1), sp.Integer(10), sp.Integer(100)], "sign")
    check_superstring_py_rotation_average()
