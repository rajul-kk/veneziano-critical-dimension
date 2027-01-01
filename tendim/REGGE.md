# Four dimensions: exchange-channel positivity in place of locality

Continues [SLIDE.md](SLIDE.md) (Theorem JJ, d = 4). By hand. Checks: `python -B -X utf8 regge.py` (seconds). Reviews at the end.

**Result in brief.** In four dimensions Theorem JJ needed condition M5: other states do not contribute more at larger impact parameter. M5 does not follow from positivity and growth (Proposition 1). Theorem LL replaces it by positivity in the exchange channel near spin 2 (E1) and a gap at one spin above 2 (E2). It gives a graviton with at least half the string's strength, and the full strength under a slightly stronger growth condition. Theorem KK uses Regge poles instead.

## Notation

P is the momentum transfer, t the energy squared, c(P) the coefficient of Theorem I in d = 4 for two separated sheets, k = K₀/V. For x > 0 put the extra factor (t'/t₀)^{−x} into the sum rule for c. This defines F(x, P), with F(0, P) = c(P). Up to a smooth factor it is the exchange amplitude at spin J = 2 + x. The images of Theorem JJ give

F_T(x, P) = k/(P² + 2x/α') + bounded terms.

## Comparison lemma

*If F(x, 0) is finite for 0 < x < x₀, then ⟨F(x)⟩ ≥ ⟨F_T(x)⟩ = (kn/2) ln(1/x) + O(1) as x → 0,* for the average over 0 < P < λ, where λ is below twice the lightest W mass, with weight P(1 − P/λ)⁷(1 + 7P/λ). The weight fixes n > 0.

*Proof.* The scattering of sheet i off sheet j is elastic, so all partial waves are positive. The weight keeps them positive (computed: `regge.py`, and an internal review up to spin 2000). The factor (t'/t₀)^{−x} is positive and does not depend on P. The absolute value of the integrand is at most C times the one at P = 0, so the average and the energy integral can be exchanged for x > 0. ∎

At x = 0 both averages are infinite and the comparison says nothing.

## Theorem LL

The sheets stay at a fixed generic separation.

- **E0.** F(x, 0) is finite for all x > 0. (Forward absorption below t^{2+ε} for every ε > 0.)
- **E1** (*exchange-channel positivity*). For 0 ≤ x ≤ x₁ and 0 < P ≤ λ, F(x, P) = ∫dρ_x(μ²)/(P² + μ²) + H(x, P), with ρ_x ≥ 0 on 0 ≤ μ² ≤ M² and |H| ≤ h. M is below the lightest massive spin-2 state.
- **E2** (*gap at one spin*). F(x₁, P) is analytic in P² at 0: nothing massless is exchanged at spin 2 + x₁.

*Under M1 to M4 with d = 4, finite volume V, E0, E1 and E2, there is a massless spin-2 singlet with*

**κ₄² ≥ K₀/(2V).**

*If moreover F(x, 0) ≤ C/x, which holds for forward absorption bounded by t², then κ₄² ≥ K₀/V ≥ 3g⁴/(8π⁴α'²m_max⁶).*

*Proof.* Let φ(x) = F(x, 0) and q = lim inf ln φ(x)/ln(1/x) as x → 0.

*Part A: κ² ≥ k/q.*
1. P²/(P² + μ²) increases with P. So by E1 P²(F − H) increases with P, for every x.
2. For P > 0, F(x, P) → c(P) as x → 0 (Abel's theorem). The masses of the ρ_x are bounded because F(x, P₀) is, so c has the form E1 too, and P²c → κ² := ρ₀({0}) as P → 0. This is an atom, a massless particle, not an accumulation of light states.
3. Given ε, choose P₀ with P₀²(c(P₀) + h) < κ² + ε. For small x step 1 gives F(x, P) ≤ (κ² + 2ε)/P² + h for all P < P₀. For P₀ < P < λ, F is bounded by step 1.
4. Also F(x, P) ≤ φ(x) + 2h. Use this for P² < 1/φ(x), which is below P₀² for small x because φ(x) ≥ kα'/2x + O(1), and step 3 above it: ⟨F(x)⟩ ≤ (κ² + 2ε)(n/2) ln φ(x) + O(1).
5. The comparison lemma, along a sequence of x that realises q, gives (κ² + 2ε)q ≥ k. Let ε → 0.
6. For x near 2 the integral converges at P = 0, so the next divided difference of A is finite there. Hence the residue is linear in z: spin 2.

*Part B: q ≤ 2* (from the first review; step 2 repaired after the second). Let b = 2l/√t' for the partial wave l, and φ_{>B} the part of φ from b > B.
1. By E1 F(x, P) ≤ K/P² for 0 < x ≤ x₁ and small P.
2. At P² = −m² < 0 the Legendre polynomials are positive and grow like e^{c'mb}. For x = x₁ the sum still converges there, for small m. So φ_{>B}(x₁) ≤ C e^{−c'mB}.
   - *Convergence.* The kernel also depends on P², and its Taylor coefficients in s = −P² alternate in sign, so positivity alone is not enough. But absorption starts at t_th > 0, so these coefficients are at most C₀R^{−k} times the kernel at s = 0, for some R > 0.
   - Let M_n ≥ 0 be the n-th Taylor coefficient with the kernel held at s = 0, and f_n that of F, finite by E2. By Martin's induction all M_n are finite and M_n ≤ |f_n| + C₀ Σ_{j=1..n} R^{−j}M_{n−j}. So Σ M_n m^{2n} converges for small m.
3. For 0 < y < x < x₁ Hölder's inequality gives φ_{>B}(x) ≤ C φ(y) e^{−c'mBθ} with θ = (x − y)/(x₁ − y).
4. For b ≤ B and P = 1/(2B) the Legendre polynomial is at least 7/8, and for large B the kernel changes by less than a quarter. So φ(x) ≤ 2F(x, P) + 3φ_{>B}(x).
5. By step 1 F(x, P) ≤ 4KB². Take B proportional to ln φ(y)/(x − y). Then φ(x) ≤ C (ln φ(y))²/(x − y)² for all y < x.
6. So φ(x − η) ≥ 2φ(x) for η = C φ(x)^{−1/2} ln φ(x). Repeat. The steps add up to at most C'φ(x)^{−1/2} ln φ(x). If that were less than x, φ would be infinite at a positive point, against E0. So φ(x) ≤ C x^{−2} ln²(1/x). ∎

**Sharpness.** F = (k/2)/((x + P²)² + P²), with α' = 2, satisfies E0 to E2. It exceeds the images in every partial wave for ln t' > 3.42 (argued and computed in an internal review), and its pole has strength k/2. So ½ cannot be improved without a further condition. Crossing has not been tested for it.

**What E1 means.** Exchanged light states near spin 2 add up with positive strength, as squares of couplings do.
- It is not circular: a continuum of light states without a graviton satisfies it, and it names no massless state.
- It is an assumption, and it carries the content of the theorem. Unitarity in the exchange channel holds at spins 2, 4, 6, ... . Example 2 below, added to the images, passes E1 at x = 0, 2 and 4 and fails it at x = 0.01. So integer spins do not support E1 where it is used.
- It cannot be derived from positivity in two channels and crossing. An internal review gives a crossing-symmetric amplitude, unitary at every integer spin, that has negative strength at spin 2.05.
- For two different sheets the strengths are products g_i g_j, not squares. In the string example only the graviton is lighter than M, and E1 holds.
- An earlier version averaged over the positions of the sheets to get squares. That fails: light W pairs then spoil the positivity of the average.

## Proposition 1 (positivity and growth are not enough)

*Positivity in impact parameter, growth I2 and simple singularities I3 do not imply a massless pole.* Let u be ln t' up to a factor. Three examples of positive contributions that cancel the pole of the images:

1. *Growing rings.* O_u(b) = (k/π)(ln u/u)(b/u)² e^{−b²/u²}, u > 1. The transform is k u ln u (1 − s)e^{−s} with s = u²P²/4, and its integral over u is −k/P² + finite. (With polynomially bounded amplitudes the Gaussian must be replaced by a profile that vanishes beyond b ~ u.)
2. *Regge poles only* (from the review). O_u(P) = k[sin(uP)/P − 2a]e^{−auP²}, u ≥ 3.42a. In x these are the trajectories J = 2 − aP² ± iP and J = 2 − aP².

3. *Slow diffusion* (from another review, [report](../independent/review74/report.md)). O_u(P) = k u w(u)[2e^{−2uP²} − e^{−uP²}] with w(u) = Σ_{n≥0} (1 − e^{−u/2ⁿ})/u, in units of the mass M_s. All partial waves are positive at finite energy, the range grows only like √ln t', and crossing between t and u holds. The total is k/(P² + M_s²): no graviton.

All three violate E1 at small x > 0. In example 2 the last trajectory has negative residue. In example 3 P²F rises above k and falls again.

## Theorem KK (with Regge poles)

- **R1.** F(x, 0) is finite for some x ≤ x₀.
- **R2.** For 0 ≤ x ≤ x₀ and small P, F = Σ r_i(P²)/(x + 2 − α_i(−P²)) + regular: a finite sum of different trajectories, with r_i and α_i real-analytic and finite. Every trajectory with α_i(0) = 2 has non-zero slope there.

*Under M1 to M4 with d = 4, I3, R1, R2 and finite V, there is a massless spin-2 singlet with* **κ₄² ≥ K₀/V.**

*Proof for one trajectory with α(0) = 2.* I2 and a contour argument make F analytic for x > 0, P > 0, so α_i(0) ≤ 2. By Landau's lemma F(x, 0) is finite for all x > 0. At P = 0 positivity needs no average: F(x, 0) ≥ F_T(x, 0), so a trajectory with α(0) = 2 exists and r(0) ≥ kα'/2 > 0. By I3 and I2 α = 2 − aP² + ... with a > 0. So ⟨F(x)⟩ = (r(0)n/2a) ln(1/x) + O(1), and the lemma gives κ² = r(0)/a ≥ k. With several trajectories the same steps give Σr_i(0)/a_i ≥ k. Spin 2 as in LL. ∎

The slope condition is needed: F = 2k/(x + P²) − 2kP²/(x + P⁴) has the logarithm of the images but no pole at x = 0.

Example 2 shows that R2 cannot be weakened to "meromorphic in J". There trajectories meet with singular residues. LL needs no such clause.

## What is known

That a trajectory 2 − aP² produces the massless pole through the high-energy part of the dispersion integral is standard ([2007.15009](https://arxiv.org/abs/2007.15009), [2007.12667](https://arxiv.org/abs/2007.12667)). [2410.21499](https://arxiv.org/abs/2410.21499) proves a Tauberian theorem in the other direction, from the pole to the absorption. [2212.04975](https://arxiv.org/abs/2212.04975) uses non-integer moments of such sum rules. [2202.08280](https://arxiv.org/abs/2202.08280) bounds the growth of amplitudes with gravity, and [2006.08221](https://arxiv.org/abs/2006.08221) continues unitarity in spin. A lower bound on the pole from a known part of the absorption was not found in short searches.

## Weak points

- E1 at non-integer x is assumed. The obvious route to it, positivity in both channels, is closed. A derivation needs more input, such as integer spins together with supersymmetry.
- M1 and M3 are unchanged, and they nearly say "D-branes on a torus".
- Neither LL nor KK contains the other: KK allows light trajectories of negative strength, LL allows cuts and continua.

## Reviews

- Proposition 1 and KK ([report](../independent/attack83/report.md)): one false line, repaired. Rating of KK 3.5 to 4.
- LL ([report](../independent/attack84/report.md)): correct for fixed sheets, wrong with the average over positions, and part B proposed. Rating 4, or 4.5 with part B confirmed.
- LL and KK, internal review ([report](../independent/review75/report.md)): conclusions stand. Step 2 of part B and the slope condition in KK repaired. LL 4.5, chain 5.
