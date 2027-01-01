# Theorem and proof (computer-assisted)

**Theorem.** Let −1 ≤ m² ≤ 1/3 and 3 < D ≤ D_c(m²) = min(D2, D3, D4, D5) (README). Every Gegenbauer coefficient of every
residue of Γ(m²−s)Γ(m²−t)/Γ(2m²−s−t), with the sign of a physical propagator, is ≥ 0. For D > D_c some coefficient is < 0.
Here D2 = D4 = ∞ for m² ≥ 0, and D4 = ∞ where its quadratic has no real root (m² below about −0.91). Level n = 0 has residue 1, so take n ≥ 1; then κ ≥ 0.

Notation: g = 1+m² in [0, 4/3], d = D−1, c = n+1, κ = n−3m² = c+2−3g, w = 2j+d−1, k = n−j = 2P+ε with ε in {0,1}.

1. **One Taylor coefficient.** R_n(x) = ∏_{i=1..n}(κx/2 + g/2 + i − (n+1)/2) = n! [L^n] e^{(κx+g)L/2} (L/2 / sinh(L/2))^{n+1}. The
   plane-wave expansion in Gegenbauer polynomials gives, up to a positive factor (κ ≥ 0),
   c_{n,j} ∝ [z^k] e^{gz} H(z), H = (z/sinh z)^c 0F1(; j+d/2; κ²z²/4) = Σ h_p z^{2p}, h_0 = 1.
   So c_{n,j} ∝ g^ε T with T = Σ_{u=0..P} G_u h_{P−u}, G_u = g^{2u}/(2u+ε)! ≥ 0.
2. **Recurrence.** From the Bessel equation, with α_r = 2^{2r−1}/(2r)! and m = p+1−r,
   2p(2p−1+w) h_p = Σ_{r=2..p+1} α_r M(p,r) h_{p+1−r},
   M = (κ²−c²) r(2r−1)/2 + c[c(2r−1) − 1 − w(r−1)] − 2m[2m−1+2c(r−1)+w].
   At g = 0, d = 25 this is the recurrence of arXiv:2608.25183, whose strategy steps 3 and 4 extend.
3. **Bulk.** For a width q (3 to 6), M(p,r) ≥ 0 whenever p ≤ P−q, so h_p ≥ 0 there.
4. **Strip.** For P ≥ q put F_0 = G_0, F_a = G_a + Σ_{u<a} F_u C(P−u, a−u+1), C(p,r) = α_r M(p,r)/(2p(2p−1+w)), and
   E_R = Σ_{u<q} F_u C(P−u, R−u+1). Substituting the recurrence until the index leaves the strip gives the identity
   T = Σ_{R=q..P} (E_R + G_R) h_{P−R}. Each E_R ≥ 0, so T ≥ 0.
5. **Certificates.** [0, 4/3] is cut into 200 boxes [g0, g1]. In a box, d is fixed at d0 = min(D2, D3)(g0) − 1 (D3 only for
   g0 ≥ 1/2). D2 decreases for g < 3/5 and D3 always, so d0 ≥ D_c − 1 on the box. The numerators in 3 and 4 are polynomials in
   j, nonnegative slacks and g; every coefficient in (j, slacks) is ≥ 0 on the box (Bernstein, exact rationals).
6. **P < q.** These are fixed trajectories k ≤ 11, certified at the same d0 for all n ≥ 61.
7. **Down to D_c.** By 3-6, for n ≥ 61 all spins are ≥ 0 at d0. Gegenbauer polynomials expand positively in those of lower index,
   so they are ≥ 0 for every lower D > 3. Levels n ≤ 60 are certified by `certify.py`: at D_c itself for
   g ≤ 0.47 and g ≥ 0.62, and in between on chords in g lying above D_c (the binding scalar is certified ≤ 0 on them). There
   every coefficient except (2,0), (3,0), (4,0), (5,0) is ≥ 0. A coefficient (n, j) at lower D is a positive combination of the
   (n, j' ≥ j) on the chord, which settles every n outside 2 to 5 and every j ≥ 1. The four scalars are explicit: (2,0) and (3,0)
   are linear and decreasing in d, (4,0) and (5,0) are quadratics in d with positive leading coefficient in this window (b < 1/2), so each is ≥ 0 up to its
   (smaller) root, that is, up to D2 to D5.
8. **Sharpness.** The binding root is simple: (2,0) and (3,0) are linear in d with nonzero slope, and the discriminants of the (4,0) and
   (5,0) quadratics have no zero for 0.235 ≤ b ≤ 0.31, where those levels bind (their real zeros are at b ≈ −0.363, 0.046 and −0.765, −0.011).
   So just above D_c a scalar is negative. If some level were ≥ 0 again at a higher D, 7's argument would make it ≥ 0 at every lower
   D, so the violation persists. ∎

Reproduce (under a minute each): `alllevels.py 0 200` (steps 3-6), `certify.py` on levels 1 to 60, in ranges of a few levels run in parallel (step 7; about a minute), `check.py audit` (step 4's
identity, the `strip` encoding and the signs on 400 random exact cases), `check.py gamma` (step 1 against the amplitude itself),
`check.py published` (at g = 0, d = 25 the bulk polynomial equals eq. S33 of arXiv:2608.25183 and the strip polynomial matches its
published data: 1360 monomials, degrees (12, 22, 11), integrality, minimum coefficient), `check.py widths 0 200` (about 100,000
coefficients up to level 60, computed directly at both ends of every box, in the region steps 3 and 4 claim).

Status: computer-assisted; it relies on python-flint. One self-review in a separate session, with its own code but
not by an independent reviewer, found no gap beyond the simple-root and n = 0 remarks now in the text. `hyper.py` re-proves the all-level step by a separate 2D run
([HYPERGEOMETRIC.md](HYPERGEOMETRIC.md)). arXiv:2201.12331 posed the question ("Proving this fact fully ...").
