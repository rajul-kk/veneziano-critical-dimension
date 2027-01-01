# Hostile review of tendim/HETEROTIC.md

Marks: **[C]** computed in `check.py` (exact, about 5 seconds), **[H]** by hand, **[R]** read in the source.

## Verdict

No fatal error. Every number I tested survives, including the sign and the crux in step 5, which I recomputed from the supergravity action without the heterotic string. But the content is small: Lemma 1 is known in the literature (its form, its tree-level character and its reason), Lemma 2 is a textbook result, and Theorem Λ is a one-line corollary of these and of a paper from December 2026. I found no source with the combination.

**Rating 3.5. Novelty 3.** It is above "incremental" for one reason: the anomaly answers, in ten dimensions, a question that the December paper leaves open (how to get the coupling without the worldsheet). With the shorter hypotheses below written out and checked: about 4.5, novelty 3.5 (estimate).

## Findings, most severe first

**1. Theorem Λ is a one-line corollary, and the quoted paper contains more than the file says. [R]** In arXiv:2612.39162:
- β is the coupling of the curvature-squared cubic vertex. Appendix A.3 calls it β₀ and says that the six-point equation in the mixed sector fixes β₀ = β; eq. 3.32 with their exponential factor restored gives B₀₀₊₊ = βB_S. So "β = strength of R²" is already there, in four dimensions. Lemma 1 is not needed if their mixed gluon-graviton equations are accepted. Its one real use: with it, only the pure-gluon equation is needed.
- 1/β is either infinite or one of the massive levels, already before finite spin is used (eq. 4.17). Finite spin at the first massive level then gives β ∈ {0, 1/m₁²} (section 5.1). Their other input is a contour condition, positivity, simple poles and a gap.
- Table 1 lists the coupling ratio 4/k for toroidal SO(32) and E8 × E8, so the answer at level 1 is written there as a string fact.
- They ask, as an open problem, how to get the level without the worldsheet. The word "anomaly" does not occur (text search). In ten dimensions the anomaly answers this. That is the new point, and it should be the headline.
- Theorem Λ needs only β = γ/K = λ, so m₁² = 1/λ. The identity K = κ² enters the Corollary γg² = K², not the mass.

**1b. Lemma 1 is known in more detail than the file says. [R]** Sections 1 and 2 of hep-th/9210099 (de Roo, Suelmann, Wiedemann) give, in schematic form without numerical factors:
- the tree action φ⁻³{(α'/κ²)R² + β trF²} and its quartic partner α'κ²φ⁻³((α'/κ²)R² + β trF²)², with β the gauge kinetic coefficient (eqs. 30, 31). The (trF²)² term is then ∝ α'κ²/g⁴, the structure of γ = λK. The numerical factor cannot be compared, because the source is schematic;
- the statement that supersymmetrising the Lorentz Chern-Simons term, with an a priori free coefficient, produces these terms, apart from ζ(3)X (after eq. 36; the work is Bergshoeff and de Roo 1989);
- the reason why the other F⁴ invariants are not tree level: they need B∧F⁴, and its gauge invariance forbids the factor φ⁻³.

The file credits the form of the (trF²)² term. It should also credit the absence of trF⁴ and the role of the scaling. What remains new is a short proof on a circle.

**2. The scaling assumption carries part of the answer. [H, C]**
- It says that in one frame all masses and the ratio κ²/g² do not depend on the dilaton. The ten-dimensional theory has no other parameter. κ²/g² has dimension length². So m₁² = (pure number) · g²/κ² follows from the assumption and dimensional analysis alone. The output of Theorem Λ is the number 1, not the form of the law. The file should say so.
- The number also depends on it. If T scales as radius^p, the first-order equation gives T_gluon/T_yyyy = 3/((1 − p)(3 − p)): 3/8 at p = −1, 1/5 at p = −2, −3 at p = 2 (computed at integer p from −3 to 3 for N = 3; the formula is my fit to these values). At p = 1, the type I case, the ratio is not fixed and trF⁴ is allowed. Only p = 0 gives 1.
- It is not hidden string input beyond this: it does not say that extended objects exist. "Tree level with gravity and gluons at the same order" is the honest name.

**3. The reduction to 4D has a gap for E8. [R, H]** The paper assumes that the massless channels close on the multiplets kept. Reduction adds six Abelian vector multiplets, and the paper says that such cases must be checked separately.
- For SO(N) and four external gluons this is harmless: a singlet exchanged at s₁₂₃ = 0 gives a product of two traces of three. Their footnote 23 makes the same remark for one of the two projections.
- For E8 the published proof is Appendix D, which starts from *mixed* amplitudes. There a gluon pair and a graviton can couple to an extra Abelian vector as far as colour is concerned. This is not covered. Also, E8 has no independent trF⁴, so "single trace" and γ are ambiguous for it.
- *Repair:* take external gluons in so(16) ⊂ e8. The other 128 states are odd under a Z₂, so they are not exchanged between three so(16) gluons and the rest. The SO(N) argument then applies. This is by hand and should be written into the file.

**4. The parity condition C is an assumption and remains one. [R, H]** For gluons with momenta in a 4D subspace a violation is indeed a term ε₁₀(p,p,p,p,e₁,…,e₆). The paper shows that C fails at one loop and in other tree expansions. The scaling assumption removes the most dangerous source: B∧F⁴ cannot carry the tree factor, see finding 1b. Contact terms with more derivatives, and massive exchange, are not excluded by this.

**5. Step 4 argues uniqueness the hard way. [H]** The helicity count is four-dimensional. In ten dimensions one line is enough: divide the four-graviton amplitude by the right factor t₈F⁴. A local ambiguity at first order in λ would be a polynomial in the left polarisations with no momenta, gauge invariant in every leg. There is none. So the poles fix the amplitude.

**6. The section "What the equation does without six gluons". [C, H]**
- The variance identity is right for a sum of heterotic amplitudes with one g² and positive weights that sum to 1. Positivity of the weights must be stated. It is automatic only if the levels of the members do not coincide.
- "Mixtures die at four gluons" uses Lemmas 1 and 2, that is, supergravity with ten-dimensional anomalies. It is not a statement from four gluons alone.
- The statement about `gravmin.py` (P = 2, P = 3) comes without a command. The script has a mode called `gamma`, but there γ is the coefficient of stu in G, not the contact term meant here. I found no mode for γ = K² and did not rerun anything.

**7. Small points.**
- "The strength of gravity is an output" is misleading. Given κ and g, the output is the mass.
- The table row "heterotic, four gluons" is right. The heading "the anomaly fixes the last constant" is right for four gluons only.
- The normalisation sentence is right but easy to misread. With tr T² = 1 in the SO(32) vector the long roots have length² 1. With tr T² = 1 in the SU(N) fundamental they have length² 2, and the law would read m₁² = g²/(2κ²).

## What I could not break

- **The universal number, without strings. [C]** From the action (1/2κ²)(R − H²/12) − F²/4g² with H = dB − c A^a dA^a + λ tr(ω dω), I computed the vertices hBB, BAA and Bhh for random rational polarisations. They equal (YM + z trF³) ⊗ YM with z = 2λ. The same comparison returns |c| = κ²/g² without input, which tests all normalisations. Next, four left polarisations along y: only gluon exchange contributes, and all poles cancel at first order in z. The result is γ = zK/2 = λK. This agrees with the string: γ = α'K/4 from the closed form [C], with λ = α'/4 and z = α'/2 from the textbook vertex [R].
- **The sign. [C, H]** The script fixes the relative sign of the two Chern-Simons terms against γ. The sign that the anomaly requires is by hand. In the same convention the gauge term is +(κ²/g²)A^a dA^a = −(κ²/g²) tr(A dA) for real antisymmetric matrices. Factorisation of the anomaly with p₁(R) − p₁(F) then needs +(κ²/g²) tr(ω dω). So λ > 0, γ > 0 and β > 0. The opposite sign would give a pole with negative norm.
- **Step 2. [H]** Rescaling the circle and shifting A_y (with the shift of B from the Chern-Simons term) are symmetries of the classical reduction for neutral fields. Massive states exchanged in a tree with neutral legs are neutral, and their masses do not depend on the radius or on A_y. Field redefinitions do not change T, which is an on-shell quantity. Two-derivative exchange of graviton, B and dilaton has two powers of momentum less and does not mix.
- **Step 3. [C, H]** Own construction for N = 2 and 3, with both signs of the connection: one solution, c δδ. The parity argument holds with an R² vertex: the vertex trF³ vanishes on shell for two or three left polarisations along internal directions. So matter fields still enter in pairs, and no exchange has five matter legs.
- **Lemma 2. [H, R]** λ = κ²/g² is exact, not only tree level. In the heterotic frame it is independent of the dilaton; for type I it scales as disk over sphere. Since each factor must equal the same λ, both E8 have the same g. K = κ² for root length² 1 is by hand, from the forward limits of gluon and graviton exchange; only the colour factor 2 is computed. The match of |c| with κ²/g² above tests the same normalisation independently.
- **Known value.** g²/κ² = 4/α' in the usual vector normalisation, equal to the first heterotic level.

## Shorter hypotheses (the most useful output of this review)

**The massive pole need not be assumed.** [H] *This is mostly eq. 4.17 of 2612.39162 (a pole at −1/β must be cancelled by a zero, whose partner is a massive level), plus β ≠ 0 from the anomaly.* Two things differ: β ≠ 0 is an input there and a result here, and the dispersive product formula is replaced by g(x)g(−x) = 1.

*Assume ten dimensions, 16 supercharges, cancelled anomalies, the scaling, a graviton pole at the same order as the gluon pole (K ≠ 0), the six-gluon equation, four-gluon functions meromorphic with simple poles, and no spacelike poles. Then the single-trace four-gluon tree has a massive pole at exactly m² = g²/κ².*

*Proof.* The six-gluon equation gives G = g(s)g(t)g(u) with g = e^F, F odd, and d = −KG/(t(1 + βt)). Lemmas 1 and 2 give β = κ²/g² > 0. *g is meromorphic:* F'(s) = F'(0) − ∂_t G(s,0) is meromorphic. For generic t the poles of F'(s) and F'(s + t) do not coincide, and ∂_s log G = F'(s) − F'(s + t) has only simple poles with integer residues. So the same holds for F'. *The pole:* t = −1/β is spacelike, so G vanishes there and g(−1/β) = 0. Then g has a pole at +1/β, and G has one there for generic s. ∎

- Assumption L2, finite spin, positivity and the growth condition are not used. Super-Yang-Mills with supergravity at the same order and no massive states is excluded by the anomaly.
- With the assumptions of L3 the pole is the lowest one and the whole function follows.
- *Either-or form:* a theory of this kind either has no graviton pole at the leading order of its gluon trees, or it has a gluon resonance at exactly g²/κ². Type I is in the first class. Pure Yang-Mills trees with weaker gravity are also in it, and I see no quick way to exclude them. So "either type I or heterotic" is not proved.

**Next steps, in order.**
1. Write the theorem above, with so(16) ⊂ e8 for E8.
2. Replace C. List the parity-odd structures ε₁₀ p⁴e⁶ with 16 supercharges for six gluons. B∧F⁴ is excluded by scaling. Show that the rest are full superspace terms, or that they vanish in the collinear limit of the paper. The limit needs only one component, so this may be easier than full parity. If it fails, the theorem keeps C.
3. Remove 4D by doing the six-gluon limit with ten-dimensional polarisations.
4. Five and more gluons: at the first level the residue now has known mass and known four-point couplings. Try to fix its three-point couplings from five gluons, and then the six-gluon residue. I have no argument that this closes for all n.

**Could it reach 7?** Not with steps 1 to 3: about 5. A theorem for all n in the heterotic branch, next to the open-string one, could be a 7. I see no concrete way to do step 4, and the published work leaves it open too.

## Novelty search

| Source | Read | Bearing |
|---|---|---|
| 2612.39162 | introduction, sections 1 to 3 in large part, 4.3, 5.1, 6, appendix A.3; text search for anomaly | β, its two values, β = curvature-squared coupling; no anomaly |
| hep-th/9210099 | sections 1 and 2 | the content of Lemma 1 in schematic form, see finding 1b |
| 1604.00324 | sections 3, 6, 7 and appendix B in part | t₈(trF² − trR²)² at tree level, not renormalised because supersymmetry links it to three-point terms |
| 2610.12318 | abstract, text search | with gravity, no single-trace F⁴ |
| 2606.09980 | abstract | leaves the ratio of gauge and gravity strength open |
| 2212.03871 | abstract, section 3 in part | g²M_P² ≤ 2M_s² from unitarity in 4D, with the heterotic string at the maximum |
| hep-th/9512081 | abstract | protected terms |

Three web searches for the anomaly together with the bootstrap, or for the string scale from the anomaly, found nothing. A longer search could.

## Open gaps

1. C (no parity-odd six-gluon tree) is assumed.
2. Closure for E8 with six extra Abelian vectors: needs the so(16) argument in the text.
3. The scaling assumption: its content should be stated as in finding 2.
4. Five or more gluons.
5. The `gravmin.py` statement needs a command, and a check that its γ is the contact term.

## Not checked

- The derivation of the six-gluon equation and the finite-spin classification in 2612.39162 (read, not rederived), and its appendices B to F apart from passages.
- The original paper of Bergshoeff and de Roo (1989); its content is taken from hep-th/9210099.
- 1006.1352 and the exclusion of the two Abelian groups.
- Theorems 48, 55 to 59 and Theorem 43 of MULTIPARTICLE.md, and the type I row of the table.
- The local-vertex argument (step 1) of EQUATION.md, taken as given.
- The numerical coefficient of (trF²)² against the literature (the source read is schematic). My own calculation replaces this.
- The theorem with shorter hypotheses has been read by nobody else.

## Scores

| | Rating | Novelty |
|---|---|---|
| Lemma 1 | 2.5 | 1.5 (only the circle proof) |
| Lemma 2 | textbook | 0 |
| Theorem Λ as written | 3.5 | 3 |
| **The file overall** | **3.5** | **3** |
| With the shorter hypotheses, checked (estimate) | 4.5 | 3.5 |
