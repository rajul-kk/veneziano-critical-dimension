# The heterotic branch: the anomaly fixes the mass of a gluon resonance

By hand, with exact checks: `python -B -X utf8 heterotic.py` (seconds). A hostile review ([attack103](../independent/attack103/report.md)) found no error in the first version and rated it **3.5, novelty 3**: most steps are in the literature. It proposed the shorter Theorem Λ below. A second review ([attack105](../independent/attack105/report.md)) read that version, found no error under the stated assumptions, and rated it **4, novelty 3.5**.

Case 3 of Theorem 59 in [MULTIPARTICLE.md](../multiparticle/MULTIPARTICLE.md) (field-theory relations and a massive pole) contains the heterotic string and is not solved. For four gluons the paper [2612.39162](https://arxiv.org/abs/2612.39162) leaves two solutions, β = 0 and β = 1/m₁², and a free strength of gravity. It asks how to get that strength without the worldsheet. In ten dimensions the anomaly answers this.

## Setting

The four-gluon tree is t₈F⁴ · f. Its double trace, for the graviton pole in t, is at low energy

    d = K/(−t) + γ + …

Gluon poles have strength g², and tr T² = 1 in the vector of SO(32), so long roots have length² 1. Then K = κ². H = dB − (κ²/g²)ω_Y + λ ω_L, with ω_Y and ω_L the Chern-Simons forms of the gauge field and of gravity. λ is the strength of the R² term.

**Scaling assumption (S).** *In one frame a constant shift of the dilaton multiplies the tree action by a constant and changes no mass.* In words: tree level, with gluons and gravity at the same order. This carries part of the answer. κ²/g² is then the only length² in the theory, so any mass² is a number times g²/κ². What is derived below is the number.

## Lemma 1 (gluon contact term = R² term)

*Under (S) the tree-level coefficient of t₈F⁴ for Cartan gluons is c δ_(ab δ_cd), without trF⁴, and γ = λK.*

*Proof.*
1. *Circle.* Without a twist, the r Cartan gluons are joined by one vector y from the metric and the B-field. They are the N = r + 1 vectors of SO(N,1).
2. *The coefficient T_abcd is homogeneous.* In a tree with neutral external states without momentum on the circle, the internal lines are neutral and without momentum too. So a constant A_y is a gauge transformation and a change of radius is a rescaling. By (S) the volume goes into the nine-dimensional dilaton. These transformations act transitively on SO(N,1)/SO(N).
3. *First-order equation* D_[e T_a]bcd = 0 ([EQUATION.md](EQUATION.md), step 3). Its only homogeneous solution is c δ_(ab δ_cd) (exact for N = 2, 3, 4). So gluons and y have the same c.
4. *T_yyyy comes from four gravitons* with left polarisations along y, at first order in λ. A local ambiguity would be a polynomial in the left polarisations without momenta that is gauge invariant in every leg. There is none, so the poles fix the amplitude.
5. *The number.* The reviewer computed it from the supergravity action, without strings: the left factor is YM + 2λ trF³, and four y vectors give γ = λK. The heterotic string agrees (λ = α'/4, γ = α'K/4). ∎

*Known:* the (trF²)² term and its tie to R², and that other F⁴ terms are not at tree level because they need B∧F⁴ (Bergshoeff and de Roo 1989; [hep-th/9210099](https://arxiv.org/abs/hep-th/9210099), schematic). In four dimensions 2612.39162 identifies β with the R² vertex (its appendix A.3). Only the short proof on a circle may be new.

## Lemma 2 (anomaly, textbook)

*λ = κ²/g², and the gauge algebra is so(32) or e8 ⊕ e8.* Factorisation of the anomaly with trR² − trF² for one B-field; the two groups with many Abelian factors are excluded by [1006.1352](https://arxiv.org/abs/1006.1352). Both e8 factors have the same g.

So **γ g² = K²**, an equation between low-energy numbers of the four-gluon tree.

## Theorem Λ

*Assume ten dimensions, 16 supercharges, cancelled anomalies, (S), and K ≠ 0. Assume that the six-gluon tree has no parity-odd part (C), and that four-gluon functions are meromorphic with simple poles, none of them spacelike. Then the single-trace four-gluon tree has a massive pole at exactly*

    **m² = g²/κ².**

*Proof.*
1. *Six-gluon equation (quoted, 2612.39162).* It gives G = g(s)g(t)g(u) with g(x)g(−x) = 1, and d = −KG/(t(1 + βt)). For e8 take external gluons in so(16) ⊂ e8. The other 128 states are odd under a ℤ₂ and are not exchanged. The six Abelian vectors of the reduction to 4D couple only to products of two traces of three gluons and do not enter.
2. β = γ/K = λ = κ²/g² > 0 by the Lemmas.
3. *g is meromorphic.* With F = log g, F'(s) = F'(0) − ∂_t G(s,0). And ∂_s log G = F'(s) − F'(s + t) has only simple poles with integer residues, so F' has too.
4. At t = −1/β, which is spacelike, d must have no pole. So g(−1/β) = 0, and g has a pole at +1/β. ∎

Step 4 is mostly eq. 4.17 of 2612.39162. There β ≠ 0 is an input.

**Corollary.** *Add finite spin at the first massive level, positivity and the growth condition of 2612.39162. Then the four-gluon tree is that of the heterotic string with SO(32) or E8 × E8, and m₁² = g²/κ² is its first level.* (Current-algebra level 1.)

*In words.* Under these assumptions no local corrections make super-Yang-Mills and supergravity at the same order a consistent tree-level theory. The gluon amplitude has a pole at exactly m² = g²/κ².

*What was known.* An R² correction to the graviton vertex at weak coupling needs an infinite tower of higher spins at the scale of its coefficient ([1407.5597](https://arxiv.org/abs/1407.5597)). With λ = κ²/g² from the anomaly this already suggests a tower at mass of order g/κ or below, without C, (S) or six gluons. New here are the exact value and that gluons see the pole.

**Not proved: "either type I or heterotic".** Theories whose gravity is weaker than their gluon trees escape (S). Type I is one. Pure Yang-Mills trees with weaker gravity are not excluded either.

## Can the parity assumption be dropped?

Not by symmetry. For gluons with momenta in a 4D subspace, a 4D reflection times an internal reflection is a rotation in ten dimensions. So CP holds automatically, and so does the internal SO(6), which is all that the published argument needs to cancel regular terms. But the pole side of the six-gluon equation carries the factor E₁₂₃₄, which is odd under the 4D reflection (eqs. 2.33 and 3.4 there). So CP is satisfied identically and gives no equation. What the poles determine is the ten-dimensional term ε₁₀ p⁴e⁶ of the six-gluon tree at that point, and C says that it vanishes. (S) excludes its simplest source, B∧F⁴. At the lowest order no such six-gluon tree exists. With two more powers of momentum one does: e^(−2φ) H∧d†(tr F²)∧tr F², which is gauge invariant, obeys (S), and has the shape that spoils the second order of 1/(1 + βs) (attack105, computed). Whether ten-dimensional supersymmetry forbids it is open. If it does to all orders, C can be dropped.

## What γ g² = K² does without six gluons

For a mixture Σ wᵢ Het(Mᵢ) with wᵢ > 0, Σ wᵢ = 1 and one g, γg² − K² is a variance, so all scales are equal. This uses the Lemmas, so it is not a result from four gluons alone. It does not fix the amplitude: the open superstring's four-photon function can be added to d and raises γ, not K.

## Weak points

- Four gluons only. For five and more nothing is shown, and we know no concrete way.
- (S), C and the six-gluon equation are inputs; the last was read, not rederived.
- Anomalies are an input, unlike in Ω′ ([MEET.md](MEET.md)).
