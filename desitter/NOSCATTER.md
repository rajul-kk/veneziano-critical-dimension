# Which vacuum universes never scatter?

Continues [GRAVITY.md](GRAVITY.md). Checks: `python -W ignore noscatter.py near selfdual`, `... search0` (also `search1`, `search2`; 40 s each); interval proofs: `python -X utf8 noscatter_cert.py same`, `turned`, `scatters`
(needs `pip install python-flint`; 1-2 minutes each); expansion near de Sitter: `python -W ignore -X utf8 nearproof.py` (one minute). **[P]** proved by hand, **[I]** proved with interval arithmetic, **[C]** computed, **[L]** literature. Statement 5 has been attacked by a hostile referee and survived; the rest is not refereed yet.

**Setting.** D = 4, vacuum, Λ = 3, smooth infinities I⁻ and I⁺ both ≅ S³, every light ray running from I⁻ to I⁺. Data at each end: conformal class 𝔥 and E = Ω⁻¹Weyl(n,n), Ω > 0 inside. The universe *never scatters* if a
diffeomorphism φ: I⁻ → I⁺ gives φ*𝔥₊ = 𝔥₋ and φ*E₊ = −E₋ (in Anderson's sign convention, S = id up to a diffeomorphism).

## Answer

| | Statement | Status |
|---|---|---|
| 1 | Never scattering ⇔ the universe continues through infinity into a copy of itself, so it closes up into a smooth conformal spacetime, an S³ bundle over a circle (circle × S³ if φ preserves orientation) | [P] from [L] |
| 2 | Algebraically special (with a repeated principal congruence smooth up to I^±) ⇒ never scatters; φ follows the congruence | [P] from [L] |
| 3 | The converse is **false**: there are universes of general type (Petrov I) that never scatter | **[I]** |
| 4 | Not every homogeneous (Bianchi IX) universe avoids scattering; not even the self-dual ones do | [I]; self-dual part [P] near de Sitter by 5 |
| 5 | Near de Sitter the converse holds among homogeneous universes: never scattering ⇔ two equal axes | **[P]**, exact computer algebra (`nearproof.py`) |

So the guess in GRAVITY.md, "never scatters = algebraically special", is wrong in general but right near de Sitter among homogeneous universes. A complete classification is **not** achieved.

**1.** Data at one infinity determine the solution on each side of it (Friedrich) [L]. Continuing through I⁺ replaces Ω by −Ω, so the next universe has data (𝔥₊, −E₊) at its past infinity. It is the original one exactly when φ exists.

**2.** Take the shear-free geodesic null congruence k along the repeated direction (Goldberg-Sachs). Smoothness up to infinity makes its physical expansion behave as 1/s at large affine parameter s, so with ρ' = ρ² one has ρ = −1/(s+iΣ), Σ constant on each ray. If Σ = 0 the
congruence would focus at finite s inside the universe. So the twist never vanishes, and the reduction of Hill, Lewandowski and Nurowski ([0709.3660](https://arxiv.org/abs/0709.3660), (3.23)-(3.28), Corollary 3.13) applies near every ray: g = ĝ/cos²(r/2) up to a function
constant on the rays, with s = Σ tan(r/2) and ĝ periodic in r with period 2π. The angle r is fixed invariantly by ρ/ρ̄, so the shift F: r → r+2π is globally defined. F preserves ĝ, maps I⁻ (r = −π) to I⁺ (r = π) and changes the sign of cos(r/2). Hence φ = F gives 𝔥₊ = 𝔥₋, E₊ = −E₋. ∎
In de Sitter space F is the antipodal map, since every light ray from I⁻ ends at the antipodal point. The periodicity is theirs (stated locally); the consequence for I^± is what is added. It covers Taub-NUT-de Sitter and the Plebański-Carter family, but we do not know how many other global examples exist.

**3.** Homogeneous metrics on S³ with axes e^{β₁}, e^{β₂}, e^{β₃}, Σβ = 0, u = 1/size, in conformal time:

  β' = uq, q' = w, w' = Gq − (D Ric(β)[q])₀, u'' = Gu, G = u²q²/2 − R/6  (₀ = trace-free part).

This is regular at u = 0, where w is the free datum E up to a constant. Start at the moment of smallest size with shape along (1,1,−2) and shear along (1,−1,0). Exchanging axes 1 and 2 then reverses time, so the two ends agree as soon as, at the first zero of u, β₁ = β₂ and w₃ = 0: two conditions, two parameters.
A Krawczyk test on validated Taylor steps proves an isolated solution within 10⁻¹⁸ of

  e^{2β₁} = 1.229752336283072, first shear component β₁' = 0.9195555760361837, half conformal time 2.357424890423810,

with e^{2β} = (1.06361, 1.06361, 0.88397) and w = (−2.27418, 2.27418, 0) at I⁺. *Type I:* at I the complex Weyl matrix is diag(a+ic, −a+ic, −2ic) with a ≠ 0, whose eigenvalues are all different. A second solution (`turned`) returns with its axes turned cyclically, which is a rotation of S³.
A 40-second random search in this one plane finds 29 and 27+36 such solutions of the two kinds, with half times from 1.8 to beyond 6 [C]. More appear with longer times; we have no proof that there are infinitely many. A second solver, in ordinary time and from `gravity_check.py`, confirms two of them to its accuracy (10⁻³ in E).

**4.** `scatters` encloses a universe with three different axes at infinity and all w_i ≠ 0. By the same symmetry its data at I⁻ are the exchanged ones with E₋ = +E₊ axis by axis. An isometry between such metrics must match equal axes, so no φ gives −E. ∎
Self-dual data (w = ± Cotton tensor, normalised on exact Taub-NUT-de Sitter) have a mismatch that tends to a non-zero multiple of ε⁴ [C].
Anderson ([hep-th/0407087](https://arxiv.org/abs/hep-th/0407087), Example 4.1, 2005) showed S = id for Taub-NUT-de Sitter, and after describing that family wrote "One expects that exactly the same behavior holds for all dS Bianchi IX metrics, and it would be interesting to see if this is the case". For S = id it does not hold.
(His sentence also refers to how the family degenerates, which we did not study.)

**5.** *Homogeneous and algebraically special ⇔ two equal axes* [P] (β_i = β_j and w_i = w_j, so the two axes stay equal in time): for diagonal metrics the Weyl matrix is diagonal, so the type is D; k = e₀ ± e₃ is then shear-free only if H₁ = H₂ and the axes 1, 2 are equal.

*Theorem.* There is ρ₀ > 0 such that a homogeneous universe with I^± ≅ S³ whose data z = (β, w) at I⁻ have size ρ < ρ₀ never scatters if and only if two of its axes are equal.

*Proof.* Every connected transitive group on S³ contains a simply transitive SU(2), so the universe is Bianchi IX. The constraint div E = 0 reads (n_i − n_j)E_ij = 0 in the frame that diagonalises 𝔥 (n_i its structure constants), so 𝔥 and E are diagonal together and three axes suffice. Write β = (x, y, −x−y), w = (X, Y, −X−Y) at I⁻ and M = (β₊ − β₋, w₊ + w₋), components 1 and 2. M is analytic near 0 and vanishes identically on the three planes "two equal axes" (statement 2, or directly from the exact Taub-NUT-de Sitter family). `nearproof.py` expands it with exact rational arithmetic, solving the equations order by order in terms tᵏe^{imt}:
- orders 1 and 2 vanish;
- order 3 is −4πΔ·v, with Δ = Yx − Xy and v = (x+2y, −2x−y, −X−2Y, 2X+Y);
- on the cone Δ = 0, parametrised by β = c(p, r), w = s(p, r), order 4 is a multiple of v. It only forces Δ = −s(7488c² + 7s²)f/1152 at next order, where f = (p−r)(p+2r)(2p+r);
- after this shift, two combinations of order 5 that no further shift can change are
  π p (576c²+s²)²(80640c²+131s²)(p+2r) f / 331776 and −π r (576c²+s²)²(80640c²+131s²)(2p+r) f / 331776.

f = 0 means two equal axes. If f ≠ 0, then p+2r and 2p+r are not zero, and p, r are not both zero, so one of the two is not zero.
Now make this uniform. Write z = ρ(z₀ + δν) with z₀ in the compact unit link of the cone and ν normal to it. M = 0 and ρ → 0 force δ → 0. The v-component of M/ρ³ has non-zero δ-derivative, so it fixes δ as an analytic function of ρ and z₀. The two combinations are then ρ⁵(T(z₀) + O(ρ)), T being the pair above. They vanish on f = 0, because there z₀ itself is an exact solution and δ is unique. The zeros of f on the link are simple, so they equal ρ⁵f·(T/f + O(ρ)), and T/f has no zero on the link: at f = 0 at least one of p(p+2r), r(2p+r) is not zero. So M = 0 only if f = 0.
*Other identifications φ.* The Cotton tensor of 𝔥 (or E, if 𝔥 is round) has constant non-zero length, so φ is an isometry up to scale. If 𝔥 is not round, φ normalises SU(2) and acts on the frame as one rotation. If 𝔥 is round, φ ∈ O(4), and it preserves orientation, since otherwise E would be both left- and right-invariant, hence zero. Either way one permutation serves both β and w: z₊ = σz₋ in the same sign convention, with σ a permutation of axes. A 3-cycle needs |z − σz| ≥ const·ρ, but M = O(ρ³). A transposition needs |z − σz| = 2 dist(z, F), with F its plane, but M vanishes on F, so |M| ≤ const·ρ² dist(z, F); hence z ∈ F. ∎

The script also compares the expansion with the numerical solver: the difference relative to the order-5 term goes to zero with ε. An earlier numerical scan (`noscatter.py near`) agrees. ρ₀ is not computed. The solutions of statement 3 are therefore a strong-field effect. The theorem also proves the self-dual part of statement 4 near de Sitter: self-dual universes with three different axes scatter.
A hostile referee (`../independent/attack64/REPORT.md`) rederived the equations, reproduced orders 3 to 5 with a separate 60-digit solver, and filled the gaps now included above.
Homogeneous universes probe only the lowest harmonics, so nothing is claimed for inhomogeneous ones.

## Prior work and novelty

| Work | What it has |
|---|---|
| Anderson, [hep-th/0407087](https://arxiv.org/abs/hep-th/0407087) | the scattering map, "no gravitational scattering" for Taub-NUT-de Sitter, the expectation above |
| Hill-Lewandowski-Nurowski, [0709.3660](https://arxiv.org/abs/0709.3660) | the circle structure behind statement 2 |
| [1904.07285](https://arxiv.org/abs/1904.07285) | the inhomogeneous Kerr-NUT-de Sitter bounces; no comparison of the two infinities found |
| [gr-qc/0202047](https://arxiv.org/abs/gr-qc/0202047) and related | chaos in Bianchi IX with Λ, which fits the many solutions found here |

| Beyer, [0710.4297](https://arxiv.org/abs/0710.4297) | the two-parameter Taub-NUT-de Sitter family with squashed spheres at both infinities |
| Cicortas, [2410.01558](https://arxiv.org/abs/2410.01558) | nonlinear scattering map near de Sitter, even spatial dimension |

We found no earlier statement of 2 in terms of I^±, nor of 3, 4 and 5. The search was not exhaustive.

**Open:** infinitely many solutions in 3 (a horseshoe argument)? Does the converse hold near de Sitter without symmetry?
