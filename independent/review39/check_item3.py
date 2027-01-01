"""Independent check for Item 3: 4-gluon YM amplitude on transverse polarizations and kappa^2 < 0 contradiction."""
import numpy as np


def ym4_ordered(p, eps, order):
    """Exact colour-ordered 4-gluon tree amplitude in D dimensions from Feynman rules (g=1).
    Mostly-plus metric diag(-1, 1, ..., 1).
    Standard colour-ordered rules:
      V3(1,2,3) = (p1-p2).e3 (e1.e2) + (p2-p3).e1 (e2.e3) + (p3-p1).e2 (e3.e1)
      V4(1,2,3,4) = 2 (e1.e3)(e2.e4) - (e1.e2)(e3.e4) - (e1.e4)(e2.e3)
      A4(1,2,3,4) = - V3_s / s - V3_t / t + V4  (check gauge invariance to fix relative signs!)
    """
    D = len(p[0])
    eta = np.diag([-1.0] + [1.0] * (D - 1))
    def dot(u, v): return u @ eta @ v

    p1, p2, p3, p4 = [p[i] for i in order]
    e1, e2, e3, e4 = [eps[i] for i in order]
    s = dot(p1 + p2, p1 + p2)
    t = dot(p2 + p3, p2 + p3)

    # s-channel: J12^mu = (p1-p2)^mu (e1.e2) + (2 p2 + p1).e1 e2^mu - (2 p1 + p2).e2 e1^mu
    # Check: V3(1,2,P) with pP = -(p1+p2):
    #   (p1-p2).eP (e1.e2) + (p2 - pP).e1 (e2.eP) + (pP - p1).e2 (eP.e1)
    # = eP . [ (p1-p2)(e1.e2) + (p1+2p2).e1 e2 - (2p1+p2).e2 e1 ]
    J12 = (p1 - p2) * dot(e1, e2) + dot(p1 + 2 * p2, e1) * e2 - dot(2 * p1 + p2, e2) * e1
    J34 = (p3 - p4) * dot(e3, e4) + dot(p3 + 2 * p4, e3) * e4 - dot(2 * p3 + p4, e4) * e3
    # t-channel: (2,3) and (4,1)
    J23 = (p2 - p3) * dot(e2, e3) + dot(p2 + 2 * p3, e2) * e3 - dot(2 * p2 + p3, e3) * e2
    J41 = (p4 - p1) * dot(e4, e1) + dot(p4 + 2 * p1, e4) * e1 - dot(2 * p4 + p1, e1) * e4

    V4 = 2 * dot(e1, e3) * dot(e2, e4) - dot(e1, e2) * dot(e3, e4) - dot(e1, e4) * dot(e2, e3)
    # Relative sign: check gauge invariance e1 -> p1
    return dot(J12, J34) / s + dot(J23, J41) / t + V4


def main():
    rng = np.random.default_rng(7)
    D = 10
    eta = np.diag([-1.0] + [1.0] * (D - 1))
    def dot(u, v): return u @ eta @ v

    # Momenta in first 4 coordinates
    def null4():
        v = rng.normal(size=3) + 1j * rng.normal(size=3)
        p = np.zeros(D, dtype=complex)
        p[0] = np.sqrt(np.sum(v * v))
        p[1:4] = v
        return p

    p1 = null4(); p2 = null4()
    Q = -(p1 + p2)
    r = null4()
    p3 = (dot(Q, Q) / (2 * dot(Q, r))) * r
    p4 = Q - p3
    ps = [p1, p2, p3, p4]

    # Random transverse polarizations to verify gauge invariance & BCJ of our formula
    eps_rand = []
    for p in ps:
        row = (eta @ p).reshape(1, -1)
        _, _, Vh = np.linalg.svd(row)
        c = rng.normal(size=D - 1) + 1j * rng.normal(size=D - 1)
        eps_rand.append(c @ Vh[1:].conj())

    # Test gauge invariance e1 -> p1
    eps_g = [p1, eps_rand[1], eps_rand[2], eps_rand[3]]
    gi = ym4_ordered(ps, eps_g, [0, 1, 2, 3])
    print("Gauge invariance check (should be 0):", abs(gi))
    assert abs(gi) < 1e-11

    # Test BCJ: s A(1234) = u A(1324)
    s = dot(p1 + p2, p1 + p2)
    t = dot(p2 + p3, p2 + p3)
    u = dot(p1 + p3, p1 + p3)
    A1234 = ym4_ordered(ps, eps_rand, [0, 1, 2, 3])
    A1324 = ym4_ordered(ps, eps_rand, [0, 2, 1, 3])
    A1243 = ym4_ordered(ps, eps_rand, [0, 1, 3, 2])
    print("KK check:", abs(A1234 + A1324 + A1243))
    print("BCJ check s A(1234) - u A(1324):", abs(s * A1234 - u * A1324))
    assert abs(A1234 + A1324 + A1243) < 1e-11
    assert abs(s * A1234 - u * A1324) < 1e-11

    # Now test our explicit transverse polarization choice e1=e2=e5, e3=e4=e6
    e5 = np.zeros(D, dtype=complex); e5[5] = 1.0
    e6 = np.zeros(D, dtype=complex); e6[6] = 1.0
    eps_T = [e5, e5, e6, e6]
    a_st = ym4_ordered(ps, eps_T, [0, 1, 2, 3])
    a_tu = ym4_ordered(ps, eps_T, [0, 2, 1, 3])
    a_su = ym4_ordered(ps, eps_T, [0, 1, 3, 2])
    print(f"Transverse choice: a_st = {a_st}, 2u/s = {2*u/s}, diff = {abs(a_st - 2*u/s):.2e}")
    print(f"Transverse choice: a_tu = {a_tu}, 2 = 2, diff = {abs(a_tu - 2.0):.2e}")
    print(f"Transverse choice: a_su = {a_su}, 2t/s = {2*t/s}, diff = {abs(a_su - 2*t/s):.2e}")
    assert abs(a_st - 2 * u / s) < 1e-12
    assert abs(a_tu - 2.0) < 1e-12
    assert abs(a_su - 2 * t / s) < 1e-12
    print("Item 3 check PASSED.")


if __name__ == "__main__":
    main()
