# Supersymmetric gluons force type I supergravity, with growth needed on one line only

By hand. One hostile review ([attack106](../independent/attack106/report.md)) found a gap in each lemma and an overclaim in the theorem. The repairs below follow it and have not been reviewed again. Rating with the repairs: **4.5, novelty 4**. Checks: `python -B -X utf8 sigma.py` (about 40 s). Continues [FORCE.md](FORCE.md) (Theorem I) and [MEET.md](MEET.md) (Ω′). Units α' = 1 in the proofs. Notation of FORCE.md: colour-disjoint gluons, A(P², t) the coefficient of g⁴, u = P² − t, x = t − P²/2, z = x², c = [A(z₁) − A(z₂)]/(z₁ − z₂) with z₁, z₂ < 0 fixed, and ⟨·⟩ the average over 0 < P < λ with weight φ = P⁵(1 − P/λ)⁷(1 + 7P/λ).

**In one paragraph.** Theorem I needed a growth condition for all complex energies, for the full amplitude and once more for the loop of the gluon tower alone. The second is proved away for the supersymmetric tower (Lemma A uses only its unitarity cuts). The first is reduced to twice-subtracted growth on one line of imaginary energy, plus growth slower than any exponential elsewhere (Lemma B). Both need some control as P → 0. With 16 supercharges and no anomalies the theory is type I supergravity with SO(32), and its Newton constant equals the lower bound. So the tower made by the gluons exhausts the sum rule at leading order.

## Lemma A: what the tower alone contributes, without any growth condition

Let D(t, P) ≥ 0 at P = 0 be the t-discontinuity of the loop with the full supersymmetric gluon tower (bosons v and fermions s), defined by unitarity: a finite sum over pairs of levels for each t. For U(N) and colour trace ½ let R₂ = g⁴/(2¹⁰π⁷α'²), twice the R_v of FORCE.md.

**Lemma A.** *liminf λ² (1/π)∫_{t>1} dz' ⟨D⟩/((z' − z₁)(z' − z₂)) ≥ R₂ ⟨λ²/P²⟩ > 0 as λ → 0.*

*Proof.*
1. *The loop.* For v + s together the integrand is t² times the momentum factor. In units where the overall constant is dropped, the loop divided by t² is ∫dL L⁻⁵ d³y exp(tX + P²Y), with X = ln χ₁₃χ₂₄/(χ₁₄χ₂₃) and Y = ln χ₁₂χ₃₄/(χ₁₃χ₂₄).
2. *Forward direction.* At P = 0 the part with X > 0 is analytic for Re t < 0 and the part with X < 0 for Re t > 0. So the discontinuity at t > 0 comes from the first alone, and

   ρ(X) := ∫dμ δ(X − X(m)) = (1/π)∫₀^∞ dt t⁻² D(t, 0) e^{−tX}, X > 0.

   This holds level pair by level pair. All terms are positive and at fixed X > 0 the length L is bounded below, so it holds for the sum.
3. *Small P.* For P > 0 and t > P² the discontinuity comes in the same way from ∫_{X>0}dμ e^{tX+P²Y}. The box of four massless lines has overlapping cuts and is treated separately. Its cut grows like t up to logarithms and does not matter. (For P > 0 the loop is defined by continuation, and the prefactor is t(t − P²).)
4. *Closed end.* With ℓ = 2π²/L, r = e^{−ℓ}: X = 2r f(angles)(1 + O(r)), Y = −ℓ/2 + O(1), and dL/L² = dℓ/2π². Put P² = s/ln T and X = x/T. Then the density is (1/4π²X) e^{−s/2}(1 + o(1)).
5. *Average.* Take λ² = τ/ln T. The measures dt ⟨D⟩/t² are positive for t > const·λ², and their Laplace transforms converge for every x > 0. By the continuity theorem for Laplace transforms the measures converge, on every range [aT, bT], to (1/4π)⟨e^{−P²τ/2λ²}⟩ dt.
6. *Sum.* dz'/z'² = 2dt/t³ to leading order. So a compact range of τ = λ² ln t gives a constant times λ⁻²∫dτ⟨e^{−P²τ/2λ²}⟩, and the rest of t > 1 is positive. Let the range grow to (0, ∞): the integral tends to 2⟨λ²/P²⟩. The constant is the one of FORCE.md. ∎

(An earlier proof used all moments in P². They are infinite from the second on, because of massless exchange.)

*Check.* Step 2 was tested against the level sums of `../independent/attack66/disc.py`: ∫_{X>0} X e^{−τX} from the moduli is 0.01556, 0.00915, 0.00512 at τ = 1, 2, 4, and 0.01561, 0.00920, 0.00516 from the levels up to t = 12.5 with the predicted constant 1/4π above.

*What it replaces.* For the supersymmetric tower, the clause of I2 for A_v. The bosonic tower alone (Theorem I without supersymmetry) is not covered.

## Lemma B: growth on one line is enough

**(L)** *For small P > 0:*
- *L1. A is analytic in t off the real axis, and for every ε > 0 |A| ≤ C_ε(P)e^{ε|t|} there for |t| ≥ 1, with ∫₀C_ε(P)P⁵dP finite (averages over arcs are enough);*
- *L2. on the single line Re t = P²/2, A = o(|t|²), and |A| ≤ C(P)|t|² for |t| ≥ 1 with ∫₀C(P)P⁵dP finite.*

**Lemma B.** *Under (L) and I1, for every T: ⟨c⟩ ≥ (1/π)∫_{E<t<T} dz' ⟨Im A⟩/((z' − z₁)(z' − z₂)) − (a constant that does not depend on T or λ), E fixed.*

*Proof.*
1. *Near the imaginary axis.* In the quadrant 0 < arg x < π/2 let 0 < ε. On the imaginary axis |A e^{−εx}/(x + 1)²| ≤ const by L2, on a ray arg x = θ₀ < π/2 it is bounded by L1. The opening is less than π, so by Phragmén and Lindelöf |A| ≤ C|x + 1|² e^{ε Re x} between them.
2. *A positive regulator.* Let k_η(x) = 1/((1 + η²x²) cosh ηx). It is even in x, so a function of z. It is positive for real x, tends to 1 as η → 0, and its poles are on the imaginary axis, at x = iy₀ = i/η and x = iy_k = iπ(k + ½)/η.
3. *Contour.* Integrate A k_η/((z' − z₁)(z' − z₂)) in z' over large circles that pass between the poles. With ε < η in step 1 they contribute nothing. So

   (1/π)∫dz' k_η Im A/((z' − z₁)(z' − z₂)) = [k_η(z₁)A(z₁) − k_η(z₂)A(z₂)]/(z₁ − z₂) + (residues on the imaginary axis).

   The residue at iy₀ is O(η²)A(−y₀²), and those at iy_k are O(η²)A(−y_k²)/k⁵. All are on the line of L2. So their sum is bounded by const·C(P) and tends to 0 as η → 0.
4. *Average.* Close the contour at the same T for every P. The arcs are at most C_ε(P)e^{(ε−η)T} up to powers, so average and energy integral may be exchanged. By dominated convergence the right side averages to ⟨c⟩ + o(1). On the left, at fixed t, z' depends on P. The kernel times dz'/dt is its value at P = 0 times 1 + O(P²/t) + O(ηP²), a smooth function of P². The transform of φ decays exactly like b⁻⁹, and that of P²φ no slower. So each partial wave still enters with positive weight for t > E and small λ (`sigma.py`: the second transform is at most 0.22λ² times the first). The part t < E stays bounded as λ → 0. Drop everything above T and let η → 0. ∎

**Why L1 must hold uniformly.** If the constant in L1 may grow without limit as P → 0, the lemma is false. attack106 constructs an amplitude that contains the tower, has positive norms and obeys L2 and I3, but has no pole. The states that hide the pole sit at energies that run away as P → 0. (Positivity was argued for continuous impact parameter only.)

*The string obeys L2.* On the line t = P²/2 + iy the modulus of the integrand is e^{P²(Y + X/2)}.
- *L ≤ 1:* the integral of the modulus is at most const·∫dℓ e^{−P²ℓ/2} = const/P².
- *L ≥ 1:* the modulus grows like e^{P²(ac + bd)/2L}, with a, b, c, d the gaps in the order 1, 3, 2, 4. This is the overlap of the two massless cuts. Move the contour: a, c → (1 + iεh)(a, c), b, d → (1 − iεh)(b, d), where h is a smooth function that is 0 for ac + bd ≤ 4L and 1 for ac + bd ≥ 8L. Then Im X ≥ ½εh(ac + bd)/L (`sigma.py`: the rate is at least 0.89). So |e^{iyX}| ≤ e^{−yεh(ac+bd)/2L}, which beats the growth once yε > P². The other orders have one cut only and are treated in the same way. What remains is ∫dL/L², finite.

So C(P) ≤ const(1 + 1/P²) for the supersymmetric tower, and ∫P³dP is finite. For A = o(t²) on the line: at fixed P the exponent is P²-suppressed at the closed end, so the integral converges absolutely and the phase e^{iyX} makes it vanish by the Riemann-Lebesgue lemma. 

*And L1, in outline only.* With the massless box split off, the part X > 0 is a subtracted integral over D(t', P)/t'². Positivity gives |D(t', P)| ≤ D(t', 0), and D(t', 0)/t'² has bounded averages. So |A| is at most const·(1 + 1/P²)|t|² ln|t| on average over arcs. This is not written out.

## Theorem Σ

*Assume, in ten flat dimensions, expanding in g at fixed α':*
- **Σ1. Trees.** *The massless 10D vector multiplet of a gauge group SU(N) (N ≥ 4), SO(N) or USp(N) (N ≥ 8) has colour-ordered trees that obey the hypotheses of Theorem 40, with κ² > 0 there. (So: the counting rule (R), planar poles without tachyons, 16 supercharges, softness.)*
- **Σ2. Supersymmetry.** *The 16 supercharges act on all states. Massless species are finite in number, and no others pile up at zero mass.*
- **Σ3. One loop.** *A obeys I1, (L) and I3.*
- **Σ4. Anomalies.** *Gauge and gravitational anomalies cancel, with the help of massless forms if needed.*

*Then, with w = 1 for SU(N) and w = 2 for SO(N) and USp(N):*

**(a)** *From Σ1, Σ2, Σ3: there is a massless graviton coupled to the gluons, in the multiplet of N = 1 supergravity, and* κ² ≥ w g⁴/(2¹⁰π⁷α'²).

**(b)** *From Σ1, Σ2, Σ4: the theory at low energy is type I supergravity with gauge group SO(32) and nothing else massless, and* κ²α'²/g⁴ = 1/(2⁹π⁷) *at leading order.*

**(c)** *From all four: (b) saturates (a). All states outside the tower of the gluons together contribute o(λ⁻²) to the sum rule.*

*Proof of (a).* By Theorem 40 the trees of the whole multiplet are F·A^SYM, the open superstring's. So the loop contains the whole tower v + s: Lemma 1 of LOOP.md gives v from the gluons, and the gluinos give s in the same way. Lemma B and Lemma A, with the limits η → 0, T → ∞, λ → 0 in this order, give ⟨c⟩ ≥ wR₂⟨1/P²⟩(1 − o(1)). (w is the colour trace, step 7 of Theorem BB.) With I3 there is a massless pole of strength R ≥ wR₂, of spin at most 2 by step 6 of Theorem I. The states at the pole form multiplets (8_v + 8_s) ⊗ (a representation of SO(8)). Supersymmetry relates their couplings, and soft theorems forbid spin above 2. A 35_v without higher spin leaves 8_v ⊗ (8_v + 8_s). The coupling is universal and there is one graviton, since several do not interact, so R = κ². *The last three statements are quoted.*

*Proof of (b).* Mostly textbook. Super-Yang-Mills in ten dimensions is anomalous. Cancellation needs a two-form. In a multiplet of 16 supercharges with spin at most 2 a two-form comes with a spin-3/2 state, so supersymmetry is local and there is supergravity. In tr R⁶ the gravity multiplet counts 496, a vector multiplet −1 and a further gravitino multiplet −496. With n of the latter the number of vector multiplets is 496(1 − n). There are gluons, so n = 0. The gauge anomaly leaves so(32) among the groups of Σ1. (For SU(4) and SU(5), where tr F⁶ is not independent, (tr F³)² is not cancelled.) The dimension 496 leaves no other vectors. The Green-Schwarz terms and supersymmetry fix the coefficient of Σ_iτ(f_i) to be g⁶/(2¹¹π⁵κ²) (attack102), and the disk gives g²π²α'²/4. They are equal at leading order.

*Proof of (c).* For SO(32) the bound in (a) is g⁴/(2⁹π⁷α'²), the value in (b). All contributions are positive. ∎

**What (c) says about other strings.** A second tower whose trees with gluons are those of v or s would contribute at order λ⁻², so there is none. Strings that couple to gluons differently, finitely many particles, and coloured states that these gluons do not produce are not excluded.

## What is new, and what is not

- *(b) needs no loop argument.* That ten-dimensional gauge theory needs supergravity is textbook. Only the trees in it are ours. So "gluon trees force gravity" rests on (a) alone.
- *Lemma B is a variant of known work.* [2202.08280](https://arxiv.org/abs/2202.08280) derives dispersion relations with two subtractions for gravity from subexponential growth, unitarity and Phragmén-Lindelöf. Here growth on the imaginary line replaces its input about large impact parameter.
- *Lemma A* is the Regge behaviour of a known loop, obtained from positivity in the open channel. Close to it: [2403.07064](https://arxiv.org/abs/2403.07064).
- *Not found in a short search:* a lower bound on gravity from gluon unitarity, and the statement that the type I string saturates it.

## Weak points

- Σ1 is strong: the counting rule for every number of gluons, and softness at complex momenta.
- (L) is an assumption about the full order-g⁴ amplitude. That the string obeys L1 is only outlined.
- The uniqueness of supergravity and the anomaly coefficients are quoted.
- The conclusion is a known theory.
- *For a clearly higher rating* the review asks for about two of: (R) from a physical principle or from few gluons, (L) from general principles, exact completeness, or a case with less supersymmetry whose answer is not known. We have no concrete way to any of them.
