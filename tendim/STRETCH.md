# Gravity below ten dimensions is a count of stretched open strings

Continues [NINE.md](NINE.md), [LOOP.md](LOOP.md) and [SHEET.md](SHEET.md). Checks: `python -B -X utf8 stretch.py` (seconds). By hand. Two reviews, repairs included.

**In one paragraph.** NINE.md used one tower of open strings and had to assume an upper bound on the attraction. Here all open-string towers between two gluons are kept, also those that start at a positive mass m, as a string stretched over a length ℓ = 2πα'm does. Each adds a known term, e^{−ℓP}/P in nine dimensions, to the attraction at momentum transfer P. If the closed spectrum is discrete, the same function is a sum of poles. The two sums are Fourier transforms of each other. Three things follow for nine dimensions, in the limit where the extra length is much larger than the string. The strength of gravity is the density of open towers on the ℓ axis. The number of light spin-2 states grows linearly in the mass, with a sharp constant and a sharp error. The lightest stretched string has ℓ₁ ≤ L, and if ℓ₁ = L the spectrum seen by the gluons is that of a circle. In four dimensions the same argument says: two separated gluon sheets attract by Newton's law if and only if the number of open towers lighter than m grows as m⁶, and its strength is the coefficient.

## Setting

Gluons with maximal supersymmetry (16 supercharges) and coupling g in d dimensions, k = 10 − d. Gluons 1, 2 and gluons 3, 4 are colour-disjoint. c(P) is the t² coefficient of Theorem I at order g⁴, with z₁ = −η₁P⁴, z₂ = −η₂P⁴ and fixed η₁ ≠ η₂ > 0. (At z = 0 a massless tower would give an infinite term g⁴P³/|z|^{1/2}; at this z it is of relative order α'P².) In d = 4 the four polarisations are the one direction orthogonal to all momenta, or scalars are used.

- **S1.** *Trees.* Every string Y between the two edges belongs to a tower j with offset m_j ≥ 0. The trees A(1,Y,4,X) are those of the ten-dimensional open superstring with d-dimensional momenta and all masses squared raised by m_j². A gluon does not change the tower. (Derived in [FLAT.md](FLAT.md) from exchange relations without a twist. Kinematically m_j is a momentum in a flat extra direction. This is where flat directions enter.) Bosons and fermions come in equal towers (Theorem E, or supersymmetry). n_j is the number of such pairs at m_j.
- **S2.** *Completeness.* Pairs of these strings are all the intermediate states at order g⁴ in this colour structure. (Theorem I allowed others.)
- **S3.** *Discrete closed spectrum.* c(P) = κ²/P² + Σ κ_i²/(P² + μ_i²) + H(P), with κ² ≥ 0, κ_i² ≥ 0, finitely many μ_i below any bound. H comes from the string scale and may have either sign.
- **S4.** *Scaling limit.* A family of theories with √α'/L → 0 at fixed ratios of the lengths ℓ_j = 2πα'm_j, 1/μ_i and L. In the limit H is negligible against K₀P^{k−2}. (L = K₀/κ² is defined because κ² > 0 already in a single theory: the tower at m = 0 makes c diverge, and with S3 and H bounded only κ² can do that.) (This is condition J3 of NINE.md again.)

For nine dimensions: exactly one tower has m = 0, the next has ℓ₁ > 0.

## Lemma (one tower)

*For ℓ > 0 or k = 1, a pair of towers with offset m contributes, up to relative corrections of order α'P² (and P²/m² if ℓ > 0, for P ≪ m), K₀ G_k(ℓ; P), where G_k(ℓ; P) = ∫d^kq/(2π)^k e^{iqℓ}/(q² + P²) and*

**K₀ = (4π²α')^k g⁴/(2¹⁰π⁷α'²).**

*Proof.* Bosons and fermions together have share 1 of the t² coefficient, so the oscillators drop out at leading order. In d dimensions the integrand of Theorem I gets the factor (8π²α'/w)^{k/2} for the missing loop momenta and e^{−m²T}, T = 2πα'/w, for the offset. With s = πα'w/2 the exponent is −sP² − ℓ²/4s and the measure is (4πs)^{−k/2}ds. That is the heat-kernel form of G_k. ∎

For k = 1, G₁ = e^{−ℓP}/2P. For d = 4, K₀ = 4π⁵α'⁴g⁴. This equals κ₁₀² for D3-branes (g² = 4πg_s in the present normalisation). No ten-dimensional gravity was used.

## Theorem GG (nine dimensions)

Let L = K₀/κ², S(M) = Σ r_i over all spin-2 states with μ_i ≤ M, the graviton included (r = 1), and S(M−) the same with μ_i < M.

*Under S1 to S4 with d = 9, in the limit √α'/L → 0 (item 2 holds in a single theory if H is bounded):*

1. *Identity.* **2δ(x) + Σ_j n_j[δ(x − ℓ_j) + δ(x + ℓ_j)] = (2/L) Σ_i r_i cos(μ_i x)**, *as distributions.*
2. *Gravity is a density.* κ² > 0, there are infinitely many towers, and **κ² = K₀ · lim ½·#{towers with ℓ_j ≤ X}/X.**
3. *Sharp count.* For every M > 0, **S(M) ≤ LM/π + L/ℓ₁** and **S(M−) ≥ LM/π − L/ℓ₁.**
4. *Stretched strings must exist.* **ℓ₁ ≤ L**, *that is, there is an open tower with 0 < m ≤ K₀/(2πα'κ²). There is a massive spin-2 state with μ₁ ≤ π(1/L + 1/ℓ₁) ≤ 2π/ℓ₁.*
5. *Rigidity.* If ℓ₁ = L, then μ_n = 2πn/L with r_n = 2 and ℓ_j = jL with n_j = 2: *the spectrum seen by the gluons is that of a circle of length L.*

*Proof.*
1. By the Lemma c = (K₀/2P)[1 + Σ n_j e^{−ℓ_jP}]. By S3 and S4 c = κ²Σ r_i/(P² + μ_i²). Use P/(P² + μ²) = ∫₀^∞ e^{−Px}cos(μx)dx and the uniqueness of the Laplace transform, and extend evenly in x.
2. As P → 0 the bracket is at least 1, so c → ∞ and κ² > 0. Then the bracket behaves like 2/(LP), and Karamata's theorem (n_j ≥ 0) gives #{ℓ_j ≤ X} ~ 2X/L.
3. Test the identity with a function whose transform has type ℓ₁, so that it is supported in |x| ≤ ℓ₁ and vanishes at the ends. Only δ(x) contributes. (Use type ℓ₁ − ε and let ε → 0.) The Beurling–Selberg majorant of [−M, M] of type ℓ₁ has integral 2M + 2π/ℓ₁, the minorant 2M − 2π/ℓ₁. All r_i ≥ 0.
4. M → 0 in the first bound gives 1 ≤ L/ℓ₁. In the second put M = μ₁: 1 ≥ Lμ₁/π − L/ℓ₁.
5. Equality at M → 0 means that the majorant of the point 0, (sin(ℓ₁μ/2)/(ℓ₁μ/2))², vanishes at every μ_i ≠ 0. So μ_i ∈ (2π/L)ℤ. The right side of the identity then has period L, so the left side is 2Σδ(x − nL). ∎

J4 of Theorem FF is no longer needed, and its loose constants are replaced by better ones. The price is S1 for all towers and S2. The slope L/π is sharp. The error L/ℓ₁ is reached at ℓ₁ = L; for ℓ₁ < L it is not known to be sharp. Averages of circles of different lengths also satisfy the identity, with n_j that are not integers.

**Not only circles.** An interval with the gluons at a point y satisfies the identity, with ℓ = 2nL and 2nL ± 2y. With the gluons in the middle it cannot be told from a circle. If both sets {ℓ_j} and {μ_i} are uniformly discrete, theorems on crystalline measures (Lev and Olevskii, [1312.6884](https://arxiv.org/abs/1312.6884)) say that the measure is built from finitely many translates of one lattice. Without this condition there are positive measures of this type that contain no lattice (Kurasov and Sarnak, from metric graphs, 2020). Whether a string theory uses them is not known.

## Theorem HH (four dimensions, separated sheets)

*Let d = 4 (or any d ≤ 8), in a single theory with S1, S2, inf m_j > 0 and n_j ≥ 0. Then, for κ² ≥ 0,*

**P²c(P) → κ² as P → 0 if and only if #{towers with m_j ≤ m}/m^k → ν as m → ∞, with κ² = K₀ν/(v_k(2πα')^k),**

*v_k the volume of the unit ball in k dimensions. For d = 4:* **κ² = 3ν g⁴/(8π⁴α'²).** *If c(P) = ∫dρ(μ²)/(P² + μ²) + H(P), with ∫|dρ|/(1 + μ²) finite and P²H → 0, κ² is the strength at mass zero, a massless spin-2 particle.* (H is needed: for separated D3-branes on a six-torus the sum over exchanged masses does not converge absolutely. The spin is 2 because at fixed small z the towers give a term linear in z.) *In particular finitely many towers give none.*

*Proof.* The Lemma gives c = K₀Σ n_j G_k(ℓ_j; P) up to corrections that vanish in P²c as P → 0. A density ν' = ν/(v_k(2πα')^k) of towers per unit volume of ℓ-space gives ν'∫d^kℓ G_k = ν'/P². The converse is Wiener's Tauberian theorem for the positive kernel G_k(ℓ; 1), whose Mellin transform is a product of Gamma functions without zeros on the line. For k = 6: (4π²)⁶/(2¹⁰π⁷)·6/(π³(2π)⁶) = 3/(8π⁴). ∎

**Reading.** In four dimensions two sheets of gluons at order g⁴ attract with a potential that falls like 1/r⁷, the ten-dimensional law, if there are only finitely many kinds of stretched strings between them. To get Newton's law one needs a six-dimensional lattice's worth of them. In string theory these are the strings that wind around the six compact directions. Here the six is 10 minus 4 and comes from the trees.

## What is known and what is new

Known: open-closed duality, images of branes, T-duality, and κ₁₀ from branes (Polchinski 1995). For a torus the identity is Poisson summation, and that gravity disappears when the compact space becomes infinite is standard. The closest earlier work is the annulus bootstrap ([2112.00750](https://arxiv.org/abs/2112.00750)), which bounds brane tensions from open-closed consistency and notes the link to sphere packing; ℓ₁ ≤ L is a bound of that kind in a limit. The counting method is that of sphere packing and the modular bootstrap ([1905.01319](https://arxiv.org/abs/1905.01319)). The Weyl law of spin-2 masses from the short-distance force is in [2406.00095](https://arxiv.org/abs/2406.00095). New as far as found: the start from trees with gluons and a discrete spectrum, without assuming that the extra directions form a compact space; the count, ℓ₁ ≤ L and the rigidity in this setting; and the converse in four dimensions.

## Weak points

- S1 is strong, as J0 was, and more so for the stretched strings. S2 is stronger than what Theorem I uses. General backgrounds (curved, warped, fluxes) violate S1.
- Theorem GG assumes a discrete spectrum. Without it κ² = 0 with a continuum is possible (one tower only: a flat tenth direction).
- S4 is a limit. For finite L/√α' there are corrections. The first is the factor Φ = [Γ(1 + a)/Γ(1 + a/2)²]², a = α'P², from the positions of the gluons. The share 1 of bosons plus fermions is used at z → 0.
- Theorem HH does not derive gravity in four dimensions. It says what gravity costs in open strings.
- Theorem GG needs both gluon pairs on the same stack of branes. On different stacks the strengths κ_i² are products and can be negative.
- For d ≤ 6 the two sheets must be separated, or massless loops spoil the limit P → 0.

## Open: an upper bound on gravity in four dimensions

For every k the identity has the form of the Cohn–Elkies problem for sphere packings in k dimensions. If the tower at ℓ = 0 could be treated as for k = 1, it would give κ² ≤ K₀A_k/ℓ₁^k. For d = 4, with the published constant A₆ = 5.17, that reads **κ₄² ≤ 0.103 g⁴/(α'²m₁⁶)**, with m₁ the lightest stretched string. Not proved: the tower at ℓ = 0 is infrared divergent in four dimensions, and separating the sheets slightly spoils the positivity at large μ.

## Review

A second internal review ([report](../independent/review73/report.md)) confirmed the constants, the sharp count, the rigidity and the Tauberian step, and repaired the error term of the Lemma and the conditions of HH. It rated GG 4.5 and HH 3.5.

First review ([report](../independent/attack79/report.md)): no fatal error. K₀, the constants, the rigidity proof and the Tauberian step were confirmed. It found the wrong limit in z, exact statements where only a limit was proved, a wrong "finite range", missing polarisations in d = 4 and the missing prior work. Rating: GG 4, HH 3. The chain stays at 5.5.
