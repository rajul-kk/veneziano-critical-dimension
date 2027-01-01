# Hostile review of SHEET.md (M, corollary, N) and of Theorem K, Proposition L in FORCE.md

Scripts, `python -X utf8`: `share.py` (tower shares, seconds), `wloop.py` (W loop from Feynman trees, seconds), `levels4.py [m²]` (sum rule from open-string levels in d = 4, 1 to 2 minutes; imports `../attack66/disc.py`), `tail4.py` (tail of that sum, 1.5 minutes).
**V** = verified by code here, **H** = by hand, **S** = suspected only.

**Verdict.** No fatal error. The numbers of M and N are right, and the one unproved step of M (½ < f_v < 31/45) is true and is proved below. The *reading* of Theorem M is not supported: the t² and the 1/y⁴ carry no information about spin 2 or six dimensions, and the contrast drawn with Proposition L is false at y ≫ √α'. K survives with one missing hypothesis. L survives.

## 1. Setting of Theorem M

| Point | Mark | How |
|---|---|---|
| Colour: only ab + ba, one ordering, no order-g² tree | SURVIVES | H |
| Closed strings and "gravity at the same order" | SURVIVES | H |
| "Any other states are allowed", but "all cuts start at 4m²" | GAP, repaired | H |
| S3 at P = 0 | true in string theory with non-compact sheets; hides an assumption: GAP | H; V in part |
| S1 | fair, but strong | H |
| Tachyon harmless at P = 0, at every y | SURVIVES | V, H |

- **Colour.** 1 and 4 are neutral under each other. Tree pairs aa + bb give zero. Pairs with a third sheet c do not occur. Open-closed cuts need at least one more power of g_s. Closed exchange between the two sheets *is* the annulus, in the P channel. It is not an extra term and gives no cut in t.
- **Cuts.** Step 1 puts the lowest cut at 4m². S2 admits unknown states, which may be lighter. Repair: either add "no intermediate pair below 4m² at order g⁴", or use the divided difference in z = t² at two negative points as in Theorem I. Positivity is unchanged.
- **S3.** Exchange over D⊥ flat transverse directions gives Re A ~ t²(ln t)^{1−D⊥/2} and Im A ~ t²(ln t)^{−D⊥/2}. For six this is t²/ln²t and t²/ln³t. (The 1/ln³ is the imaginary part only.) So S3 holds, but marginally. The dispersive tail falls only like 1/ln²t, so no finite energy range gives the bound quickly. In `levels4.py` 28% of the full sum rule lies above α't = 12 even at α'm² = 0.15.
 **S3 holds only if D⊥ > 2.** With compact transverse directions there is a four-dimensional graviton pole t²/P², and P = 0 does not exist. So S3 already says "no gravity in four dimensions, at least three open transverse directions, or none at all". It does not assume the answer six, but it is not innocent. "S3 is weaker than what FORCE.md needed" is misleading: it is an assumption *at* P = 0, the kind of clause that was false and was removed there. It is also a statement about order g⁴ alone; the next order grows faster (H).
- **S1.** These are the ten-dimensional trees with p⊥ = ±m, i.e. the T-dual of a Wilson line. They follow from the D = 10 trees only if one also assumes such stretched states exist with their four-dimensional phase space and no sum over transverse momentum. That is the definition of a D3-brane, not something the bootstrap gives. Say so.
- **Tachyon.** Its term is independent of t for every y, since the divergence sits at T → 0, where e^{−m²T} → 1. In the closed form below it cancels identically. WRONG DETAIL: with v alone A itself is infinite at P = 0. S3 must be read for A(t) − A(0) or for divided differences.

## 2. The numbers

- **g⁴/(16π²m⁴): SURVIVES (H; V through 1/360 units).** The multiplet has Euler-Heisenberg terms (e⁴/64π²m⁴)[(F²)² + (FF̃)²]. The forward amplitude for ε₁ ⟂ ε₃ is 16c₂t² = e⁴t²/(4π²m⁴). For *unit-normalised* states with tr TT = ½ the generator is E_aa/√2, so e = g/√2 and the result is g⁴/(16π²m⁴).
 WRONG DETAIL: the text says "colour E_aa". Read literally that is four times larger. Write E_aa/√2. The same convention is silent in Theorem I (E₁₂/√2).
- **κ² = 4π⁵g⁴α'⁴: SURVIVES (H).** ∫d⁶k e^{iky}/((2π)⁶k²) = 1/(4π³y⁴). With g² = 4πg_s it is ½(2π)⁷g_s²α'⁴, the literature value.
- **27/40 and 31/45: SURVIVES (V).** `wloop.py`, Yang-Mills Feynman trees and the forward sum rule:

| share × 360 | ε₁ ⟂ ε₃ | ε₁ ∥ ε₃ |
|---|---|---|
| W, three polarisations | 243.000 | 261.000 |
| five scalars | 5.000 | 35.000 |
| fermions (remainder) | 112 | 64 |

 So parallel polarisations give 31/45 → 37/45 and 27/40 → 29/40. The full multiplet gives the same number for both. The note's choice is the weaker one.
- **Level sums without any closed channel (V).** `levels4.py` cuts ab + ba pairs in d = 4. Every level pair is positive. At y²/α' = 5.92 the levels below α't = 12 give 0.4505 (v) and 0.7164 (v + s). A tail c/(ln t + b)³ fitted from t = 7.3 brings them to 0.629 and 1.021; expected are r = 0.609 and 1. A fit from t = 4.3 overshoots by about 13%. So 2 to 3% support, not a proof.

### New: closed form, and proof of ½ < f_v < 31/45

The t² coefficient at P = 0 is that of constant null fields F_a, F_b on the two edges. In the spinor representation the product of the two null rotations has trace 2 ± iX (⟂) or 2 + X (∥), with X ∝ t. With twists ε₁, ε₂ and s_i = sin πε_i this gives Σs_i² = Πs_i² = −X²/4 (⟂). Write sin(πε)θ₄(ε)/θ₁(ε) ∝ exp(L₁s² + L₂s⁴ + ...). Then the ⟂ share is ∝ (θ₄⁴/η¹²)(L₁ − 2L₂), the ∥ share ∝ (θ₄⁴/η¹²)(L₁ − 2L₁² − 4L₂). Both are Lambert series in the closed nome q = e^{−πw}. Ramanujan's formulas, with x = k² and **y = (π/2K)²** (here not the distance), give for the fermion tower

**f_s(⟂) = [−1 + 16x − x² + 5(1+x)y − 4y²]/(45x),**
**f_s(∥) = [−7 + 22x − 7x² + 5(1+x)y + 2y²]/(45x),** f_v = 1 − f_s.

(V: the closed form equals the series to 10⁻¹² or better, and the ⟂ one equals the position averages of `sheet.py` to all six digits compared.)

*Proof of the bounds.* Let c = √(1−x), 0 < x < 1. As √y is the arithmetic-geometric mean of 1 and c, c ≤ y ≤ ((1+c)/2)² ≤ 1 − x/2.

- *f_s(⟂) < ½* means Q = −1 − 13x/2 − x² + 5(1+x)y − 4y² < 0. For x ≥ 3 − 2√2 the maximum over y is (9/16)(1 − 6x + x²) ≤ 0. It is attained at y = 5(1+x)/8, which is below c at x = 3 − 2√2, so Q < 0. For smaller x, c > 5(1+x)/8, so Q decreases for y ≥ c. With c ≤ 1 − x/2, Q ≤ −5 − 5x/2 − x² + 5(1+x)c ≤ −7x²/2 < 0.
- *f_s(⟂) > 14/45* means −(1−x)² + 5(1+x)y − 4y² > 0. This is concave in y. At y = c it is c(10 − 4c − 5c² − c³) > 0, at y = 1 it is x(7 − x) > 0, and y lies between.
- *f_s(∥) < ½:* −7 − x/2 − 7x² + 5(1+x)y + 2y² increases with y and is at most −9x² at y = 1 − x/2.
- *f_s(∥) > 8/45:* −7c⁴ + 5(2 − c²)y + 2y² ≥ c(10 + 2c − 5c² − 7c³) > 0. ∎

So, for **every** y > 0 and not only y ≫ √α':

**½ < f_v < 31/45 (⟂), ½ < f_v < 37/45 (∥), hence C(y) > ½·g⁴/(16π²m⁴) = 2π⁵g⁴α'⁴/(4π³y⁴).**

The function f_v does not depend on the sheet dimension. So for d < 8 (H), C_d(y) > ½ g⁴ Γ(4 − d/2) m^{d−8}/(4π)^{d/2}.

## 3. What Theorem M means

- **OVERCLAIM: "grows like t², as for spin 2".** Every forward amplitude with a gap and t ↔ −t symmetry starts at t². Light-by-light scattering in electrodynamics does too. This is low energy, t ≪ 4m², and shows nothing about spin.
- **OVERCLAIM: "the fourth power is that of six transverse directions".** It is dimensional analysis. An F⁴ coefficient from a loop with four couplings is g⁴m^{d−8}. So the power is 8 − d = (10 − d) − 2 for *any* charged particle, such as one scalar in scalar electrodynamics. No ten dimensions went in.
- **Counterexample to the reading.** N = 4 Yang-Mills on its Coulomb branch obeys S2, S3 and the field-theory form of S1. It gives exactly 1/m⁴ in four dimensions, without gravity. "κ²_min" bounds a forward coefficient, not a Newton constant.
- **"A force that falls like a power of y needs exchanged states without a gap"** is a GAP: it treats y as a position. For y ≪ √α' the whole power law is one W multiplet.
- **WRONG (V, H): "in contrast with Proposition L, a finite number of states is enough".** True for y ≪ √α' only. S1 gives the trees of the string levels a form factor. For the lowest level it is Γ(−T)Γ(−U)/Γ(−T−U), with −T, −U ≥ α'm². Share of the lowest full multiplet pair in C:

| y²/α' | 0.04 | 3.9 | 19.7 | 39.5 | 79 | 158 |
|---|---|---|---|---|---|---|
| share | .9996 | .676 | .073 | 4·10⁻³ | 1.4·10⁻⁵ | 1.6·10⁻¹⁰ |

 It falls like 2^{−8α'm²} = 2^{−2y²/(π²α')} up to powers.
- **Stronger true statement.** *For y ≫ √α' every finite set of level pairs contributes O(e^{−cy²/α'}) to C, while the tower gives more than κ²_min/(4π³y⁴).* Proof: for all levels −T = √S(E_X − k) − n ≥ α'm², as E_X + k ≤ √S; the same for U. The trees are polynomials times the Beta function above up to integer shifts, and B(a, b) ≤ B(α'm², α'm²) ~ 2^{−2α'm²} up to powers. So the power law on separated sheets *is* an effect of the infinite tower, exactly as in Proposition L. This is the best support for a gravity reading, and the note says the opposite.
- **The corollary is not a corollary of M (WRONG DETAIL).** It uses field-theory trees for the W, which S1 contradicts once y ≳ √α'. If both held there, the W pair alone (27/40) would exceed the whole bosonic tower (r → ½). It is a separate statement. Call it a field-theory remark for α'm² ≪ 1.
- **Bluntly:** M is standard forward positivity (keep the known positive part of the cut) plus the known one-loop F⁴ term. The new content is the size of the bosonic share, now a theorem. It derives neither gravity nor extra dimensions.

## 4. Calculation N

- **Tree π²α'²g²: SURVIVES (H, own route).** Expanding the Born-Infeld action gives (1/32T₃)[(F²)² + (FF̃)²] for canonical fields. The forward amplitude is t²/(2T₃) = 4π³g_sα'²t² = π²α'²g²t².
- **Loop: SURVIVES (H).** In the supersymmetric case the integrand is t₈F⁴ times a constant for all orderings on one edge, and E_aa/√2 gives the same e⁴/(4π²m⁴) as in M. So g⁴N/(16π²m⁴) holds for all y. The ratio is g²Nα'²/y⁴.
- **R⁴ = λα'²: SURVIVES (H)** with g² = 4πg_s, λ = g²N, tr TT = ½. In the background the F⁴ term is H⁻¹(H^{1/2}F)⁴ = H F⁴ and F² has H⁰. So the coefficient is H exactly.
- **Double poles: SURVIVES (H).** The order-g⁴ cut contains mass-shift terms δ' and interference of the tree with the loop, both without a sign.
- **Near-sheet limit: SURVIVES (H)** as algebra: H → λα'²/y⁴ at fixed m and λ.
- OVERCLAIM: "the scattering amplitude gives H" and "AdS₅×S⁵ close to them". One F⁴ coefficient matches the known H. Metric, five-form and radius are put in by comparison. The caveats below the calculation are honest; the summary paragraph should carry them.
- COSMETIC: "at order g⁴N" should say that annuli with both edges on sheet a (order g⁴N⁰) are dropped.

## 5. Theorem K and Proposition L

- **F uses only A(X,1,2,X'): SURVIVES (H).** Exchange lemma, the k⁺ = 0 brackets, contact terms and the merged gluon all come from this tree with all X, X' in 𝒯. Jacobi, Dong's lemma, positivity and Lorentz closure use operators on 𝒯 only.
- **One copy: SURVIVES (H).** All emissions act trivially on the multiplicity space, so what one gluon reaches is v ⊗ one vector. Emission with k⁺ ≠ 0 follows by Lorentz covariance, since Λ' = 0.
- **Trees fixed: SURVIVES (H).** For b > 1 the decay in complex a leaves no subtraction. The residues are products of three-point couplings, each computable in its own frame. The sine relation then gives A(1,Y,4,X).
- **GAP (H): colour.** The loop needs strings of 𝒯 with colours E₁₄ and E₃₂, on one ordering. Theorem F leaves "two colour indices" assumed. K lists no such hypothesis. Add: *full trees of 𝒯 are single traces with colour matrices*, or derive it by factorising such trees.
- COSMETIC: "four-particle trees are enough" means infinitely many functions with arbitrary massive legs. The text says this below the theorem, the summary only half.
- **L: SURVIVES (H), with one WRONG DETAIL.** At fixed levels the external spins do not change the growth t^{1+α't₁}. The transverse integral ∫d⁸k/k⁴ is finite, so Im A = O(t/ln²t). But for massive X, Y the pole is not at a fixed distance outside the physical region: t₁ → −M_X²M_Y²/t → 0. The bound holds because the integral converges, not because of a gap. With one leg massless the edge is t₁ = 0.
- **Wording of L: SURVIVES.** It says "this argument", not "no argument". "No finite number of levels gives it" is right. Together with section 3 the same now holds on separated sheets.
- **Four-dimensional paragraph: SURVIVES (H).** V/(2¹¹π⁷α'²) = α'/(32π) at V = (2π)⁶α'³, and 1/√α' ≥ 0.5 · 2.4·10¹⁸/10.03 ≈ 1.2·10¹⁷ GeV. The lower-bound direction is right. This is the known weakly coupled open-string relation.

## 6. Novelty (short search; abstracts and search summaries only)

No lower bound of the form of M was found, and none of the emergence of transverse space from such a bound. That is weak evidence. The method is standard. Add as neighbours:
- [2112.12561](https://arxiv.org/abs/2112.12561) (calculable infrared loops inside positivity bounds), [2503.21864](https://arxiv.org/abs/2503.21864) (one-loop bounds for photons and gluons), [2012.05798](https://arxiv.org/abs/2012.05798) (known electron loop kept in the bound);
- [hep-th/9610174](https://arxiv.org/abs/hep-th/9610174) (open-string one-loop thresholds come from BPS states only): why the full tower gives exactly the W multiplet's value;
- [2501.17949](https://arxiv.org/abs/2501.17949) (forward singularities from graviton loops), for S3.

## Fix first
1. Replace the "Meaning" paragraph. t² and 1/y⁴ alone show nothing. State the exponential suppression of finite level sets instead.
2. Put in the proof of ½ < f_v < 31/45. Drop "at y ≫ √α'" from the second bound.
3. State what S3 presupposes (D⊥ > 2, no four-dimensional graviton), and no lighter cuts.
4. Separate the corollary; write E_aa/√2.
5. Add the colour hypothesis to K.

## Ratings

| Item | Rating |
|---|---|
| Theorem M as written | 2.5 to 3 |
| Theorem M with the proved share and the finite-level statement | 3.5 |
| Calculation N | 2 (a correct check of known results) |
| Theorem K | 4 to 4.5 (correct trade of assumptions) |
| Proposition L | 3 |
| Whole chain | 5 to 5.5, not raised by SHEET.md |

## Process
No existing file edited, no downloads. The sum-rule tail is a fit. K and L were checked by hand only. One advisor consultation timed out, so there is no second opinion.
