# Hostile review of tendim/HETEROTIC.md: Theorem Λ and the parity assumption

Marks: **[C]** computed in `check.py` (exact, a few seconds), **[H]** by hand, **[R]** read in the source.

## Verdict

**Theorem Λ stands under its written assumptions.** I found no error in the proof, the sign or the number, and the so(16) step meets the closure condition of 2612.39162. Three things reduce its weight:
- the sentence "In words" drops assumptions that it needs, and its qualitative part is close to known results;
- the parity assumption C cannot be removed by gauge invariance and (S). There is an explicit term that spoils it, with two more powers of momentum than B∧F⁴;
- nothing beyond four gluons is in sight.

**Rating 4. Novelty 3.5.**

## Findings, most severe first

**1. C is a real assumption, and there is an explicit obstruction. [C, H]** For any supersymmetric six-gluon tree the left side of the master equation *is* the coefficient of ε₁₀ p⁴e⁶ at the collinear point. So the question is which parity-odd trees exist. Every one of them is gauge invariant in ten dimensions. I classified them at the two lowest orders, for the two colour structures that the theorem uses (DD = tr(12)tr(34)tr(56), DS = tr(13)tr(2456)).

| Order | Gauge-invariant parity-odd trees | What the equation says there | C needed? |
|---|---|---|---|
| ε p⁴e⁶, constant weight | none: p_i∧Φ = 0 for all i gives Φ = 0; a constant B-pole residue cannot be completed either | no single-trace F⁴ (violation 2a, a its coefficient) | **no** |
| two more momenta, only field strengths | none that survives the colour symmetry at the collinear point | | |
| two more momenta, with a B-field pole | one in DD, ∝ x₂ − x₃; one in DS | the s² term of 1/(1 + βs) is β² (violation ∝ (c₂ − β²)(x₂ − x₃)) | **yes** |

- The surviving DD term has exactly the shape of the violation. It is realised by the Lagrangian term e^(−2φ) H ∧ d†X₄ ∧ X₄ with X₄ = tr F∧F. It contains H and not a bare B, so it is gauge invariant with the tree factor, and (S) allows it. On shell it is B ∧ □X₄ ∧ X₄.
- So a theory with c₂ ≠ β² is not excluded by gauge invariance and (S). Supersymmetry would force this term into it with a coefficient ∝ c₂ − β². Whether all 16 supercharges in ten dimensions allow that is the open question. This is the best next step: one term decides the first order that is open. Higher orders would still need an argument.
- What can be said without C: the absence of trF⁴ in the single trace. The file has this from Lemma 1 already, so it is a cross-check and not a gain.
- The pole at g²/κ² needs the whole series 1/(1 + βt), so the theorem keeps C.

*The section of the file is otherwise right.* A reflection in 4D times a reflection of the internal six directions has determinant (−1)³(−1)³ = 1 and keeps the direction of time. So CP is part of the ten-dimensional Lorentz group. The pole side is E₁₂₃₄ times a function of the s_ij (eqs. 2.33, 2.34), so it is odd under the 4D reflection and CP holds identically. The signed exchange R lies in SU(4), so in SO(6), and is automatic. Regular terms cancel by R alone (eq. 2.22). The sentence "Sources with more derivatives are not excluded" can be replaced by the term above.

**2. "In words" says more than the theorem. [H]** "Super-Yang-Mills and supergravity at the same order cannot be the whole tree-level theory" needs all of: 16 supercharges at six points, C, (S), cancelled anomalies, and meromorphic functions without tachyons. It should say so. Also:
- *A weaker reading is trivial.* Anomaly cancellation requires the Lorentz Chern-Simons term, and supersymmetry then requires R². So the two-derivative theory alone was never complete. The content of Λ is that *no set of local corrections* repairs it.
- *A pole somewhere follows without the anomaly* from the usual growth condition: graviton exchange grows as s² at fixed t, which strict Regge boundedness forbids. 2606.09980 uses exactly this in ten dimensions with 16 supercharges, and says that the R² coefficient "is related to the Green-Schwarz anomaly cancellation mechanism" (section 2.1.2).
- *Order of magnitude without C.* Camanho, Edelstein, Maldacena and Zhiboedov (1407.5597) show that an R² correction to the graviton vertex at weak coupling needs an infinite tower of massive particles of spin > 2, at the scale of its coefficient. They name the heterotic string as a case with nonzero coefficient. With λ = κ²/g² from the anomaly this gives a tower at mass of order g/κ or below. It needs λ much larger than the Planck length squared, that is g² ≪ κ^(3/2). It needs neither C, nor (S), nor six gluons. I did not find this combination stated in print. The file must cite it: what Λ adds is the exact value and that the pole is seen by gluons.

Suggested sentence: "Under these assumptions no local corrections make super-Yang-Mills with supergravity at the same order a consistent tree-level theory; the gluon amplitude has a pole at exactly m² = g²/κ²."

**3. What (S) contains. [H]**
- *Is a one-loop condition allowed to fix a tree-level coefficient? Yes.* The anomaly fixes the ratio of two coefficients in H = dB − (κ²/g²)ω_Y + λω_L. Both must be constants: a coefficient that depends on the dilaton would spoil the gauge variation of B. They get no corrections in the coupling. The loop order sits in B∧X₈, which multiplies both variations in the same way and drops out of the ratio. So λ = κ²/g² is exact and can be used at tree level.
- (S) contains: one common dilaton factor for the gluon and gravity trees, masses independent of the dilaton, and κ²/g² independent of it. It does not contain strings.
- It is needed. Type I has the same λ = κ²/g² and no gluon pole at g²/κ². There (S) fails, and K = 0 at the order of the disk. The eleven-dimensional theory on an interval is a second example: κ² and g² vary separately with the length of the interval, and its tree expansion contains ε₁₀ terms from the C∧G∧G coupling, so C fails too. This example is by hand and was not computed.
- (S) enters Theorem Λ only through Lemma 1. In the mixed gluon-graviton equations of 2612.39162, β is already the R² coupling (appendix A.3, eq. 3.32). With those equations, and C for external gravitons, Lemma 1 and most of (S) are not needed. K ≠ 0 at the gluon order remains. The file could offer this as an alternative.

**4. The proof of Λ, step by step. [C, H, R]**
- *Equation.* Eqs. 3.10 and 3.11 hold for G = g(s)g(t)g(u) and every β (checked with one level and β free). The equation alone never fixes β.
- *Meromorphic.* ∂_tG(s,0) = F'(0) − F'(s), and ∂_s log G = F'(s) − F'(s + t). For generic t the two pole sets are disjoint, so F' has simple poles with integer residues and g is single valued. Correct. It also covers functions with extra factors such as exp(sin): the theorem holds for them, the corollary removes them.
- *Branch.* Fixed by G = 1 at the origin. The four-gluon functions must be regular there apart from massless poles. "Meromorphic with simple poles" gives this.
- *Sign.* In the convention with massive poles at s = +m², t = −1/β < 0 is tachyonic. λ and κ²/g² have the same sign because the anomaly polynomial contains trR² − trF². The heterotic string is an anomaly-free example, which fixes the relative sign independently.
- *Other cancellations.* None. At t = −1/β the factor g(s)g(u) is not identically zero in s, and the single traces are independent colour structures for so(32) and so(16). So g(−1/β) = 0 is the only way.
- *The new pole is visible.* The residue at s = 1/β is not zero for generic t, and it has an adjoint part.
- *Not claimed, correctly:* that this pole is the lowest. "At exactly" is right, "first" needs the corollary.

**5. so(16) ⊂ e8 meets the closure condition. [H, R]** The paper asks that closure be checked when colours are restricted to a subalgebra or when Abelian vectors are present (section 1.2).
- 248 = 120 + 128. The 128 is odd under a ℤ₂ of the group, so three so(16) gluons, or two, never exchange it.
- The six extra vectors, and the second e8, enter at s₁₂₃ = 0 only through colour singlets, that is through tr(123)tr(456). This is neither DD nor DS. In the s₃₆ channel singlets give tr(36), also absent.
- so(16) has no invariant of six adjoints besides traces, since the Pfaffian has degree eight. So section 3.1 (N ≥ 6) applies, and appendix D, which needs external gravitons, is not used.
- Normalisation: with tr T² = 1 in the 16, the roots of so(16) and the 128 weights all have length² 1, as in so(32).

**6. The corollary. [R, H]** Correct. Eq. 4.17 needs positivity and the contour condition, and section 5.1 needs finite spin at the first level. With β ≠ 0 only β = 1/m₁² is left.

## Beyond four gluons

**For five or more gluons, or for all n, I see no concrete way.** The collinear trick at eight points would multiply A₅ by A₅ and A₄ by A₆. The regular terms would need a new cancellation, and the parity-odd part has more structures. The field-theory relations allow any set of functions times Yang-Mills trees, and nothing known selects one. Corollary 60 of MULTIPARTICLE.md already shows that five gluons alone are too weak.

**A cheap "type I or heterotic" statement exists at four gluons. [H, from abstracts]** Let C, finite spin and the dispersive assumptions hold for the *leading* gluon tree of an anomaly-free ten-dimensional theory.
- K ≠ 0 at that order, with (S): heterotic, with m₁² = g²/κ².
- K = 0 at that order: Yang-Mills or the open superstring with free α'. The uniqueness for planar poles is published (2609.29919, 2610.02124). Non-planar massive poles in single traces would need Theorem 57 to exclude them at K = 0.

It has three cases and not two, and it is mostly a collection of published results. The assumptions of the pieces must be matched before it is written. It would add about half a point. Pure Yang-Mills at leading order would have to go before the name "type I or heterotic" is honest. The causality argument in finding 2 does not do this: at weak type I coupling λ is below the Planck length squared.

## Novelty search

| Source | Read | Bearing |
|---|---|---|
| 2612.39162 | sections 1, 2, 3.1, 3.2, 4, 5.1, 6, appendices B and D; F in part | the equation, 4.17; no anomaly, no value of m₁ from low energies |
| 2606.09980 | abstract, introduction and sections 2.1, 3.1 in part | same setting; R² tied to Green-Schwarz in one sentence; says a coupled bootstrap may be needed for the ratio of gauge and gravity strength |
| 1407.5597 | abstract, section 3.2 in part | R² needs a tower of higher spins; heterotic named |
| 2609.29919, 2610.02124 | abstracts | open-string uniqueness from six points |
| 2610.12318 | text search | no anomaly, no Chern-Simons |

Seven short arXiv and web searches (anomaly with bootstrap, causality, species scale, heterotic uniqueness) found no source for m² = g²/κ² from the anomaly. Several gave no results at all, so this is weak evidence.

## Not checked

- Lemma 1 beyond its logic. The number γ = λK and the first-order equation were computed in the earlier review and not repeated.
- 1006.1352, and the numerical and higher-level parts of 2612.39162 (sections 5.2 to 5.4, appendices C and E).
- Whether supersymmetry in ten dimensions allows e^(−2φ) H ∧ d†X₄ ∧ X₄. I claim only that gauge invariance and (S) do.
- The classification in finding 1 assumes poles only from B exchange: by counting vectors in ε₁₀, no other massless exchange has a parity-odd factor. It was not carried to higher orders.
- The interval example in finding 3, and Theorem 57.
- 1407.5597 beyond the quoted parts; the threshold g² ≪ κ^(3/2) is a dimensional estimate.

## Scores

| | Rating | Novelty |
|---|---|---|
| Theorem Λ | 4 | 3.5 |
| Lemma 1 | 2.5 | 1.5 |
| Parity section | 2 | 2 |
| **The file overall** | **4** | **3.5** |
| If C is removed by supersymmetry (estimate) | 5 | 4.5 |
