# Hostile review of the repaired Theorem I and Theorem K (tendim/FORCE.md)

Marks: **[C]** computed here (`python -B -X utf8 check.py`, about 15 seconds), **[H]** by hand, **[S]** read in a source.

## Verdict

**The number is right. The proof has one serious gap that earlier reviews missed.** As stated, with growth assumed separately at each fixed momentum transfer, other states *can* cancel the graviton pole. I give a counterexample to the argument that satisfies I1, I2 and I3 in the channel used. One extra line in I2 closes the gap. With it I found no other break. Until it is added, "none can cancel it" is not proved and the bound is not a theorem.

## Findings, most severe first

### 1. SERIOUS, repairable: step 2 swaps a limit and an average, and this can fail [H, C]

*Where.* Step 2 ("Average c over 0 < P < λ") and step 3. Step 6 and Theorem K use the same step.

*Why.* I2 gives the energy integral for c(P) at each fixed P > 0. Positivity holds only after averaging over P. So the proof needs "average of the integral = integral of the averages". The integrand has no fixed sign at fixed P and does not converge uniformly as P → 0, so this does not follow. Strength can escape into the point P = 0, which I2 never looks at.

*Counterexample.* Set α' = 1, L = ln t, E = exp(−LP²/2). The tower gives Im A_v ≈ r t²E, hence the pole 2r/P² (up to the common normalisation). Above some energy add other states with

Im A = t² [ k(3L² − ½L³P²)E − rE + (e r⁴/k³) L⁻⁶ exp(−rP²/(2kL)) ].

- *All norms are positive.* The first term is k d/dL(L³E). In impact space it is proportional to b²L⁻² exp(−b²/2L) ≥ 0. The last term covers the small region near b = 0 where the second would win. The exact SO(7) partial waves, on the sphere and not only at high energy, are positive for every energy and spin tested (L from 6 to 100). For the first term this is the monotonic growth of √K e^{−K}I_ν(K) in K.
- *I2 holds.* At every P > 0 the sum grows like t^{2−P²/2} ln³t = o(t²).
- *I3 holds, with no pole.* The first term integrates to a constant, because L³E vanishes at both ends of the energy range apart from the lower limit. The second cancels the tower. The total c(P) stays finite: −209.6, −215.4, −215.9 at P = 0.1, 0.03, 0.01, while the tower alone gives 194, 2216, 19994.
- *Step 3 fails.* The average of c is about −216. The integral of the averaged Im A is positive and huge (2·10¹⁰ at λ = 0.1). The difference sits at P = 0.

So I1 to I3 as written allow the tower and no massless spin-2 particle. This is a counterexample at the level of the hypotheses for this one amplitude. It is not a known theory, and I did not check further crossing or factorisation conditions. In Regge language it is a fourth-order pole on the graviton trajectory, which is unnatural but not excluded.

*Repair.* Make I2 uniform enough: **for small P > 0 and |t| > t₀, |A| ≤ C(P)|t|² with ∫₀ C(P)P⁵dP finite**, for example C ∝ 1/P². Together with A = o(t²), dominated convergence then gives the averaged sum rule, and steps 3 to 6 go through. The condition is sharp here: the example has C ∝ P⁻⁶, which only just fails. The string has 1/P² and passes. Equivalent: assume the twice-subtracted sum rule directly for the averaged amplitude. That is a kind of statement studied in the literature ([2202.08280](https://arxiv.org/abs/2202.08280)), though there for the full amplitude, see finding 3.

*Knock-on.* Theorem K inherits the gap. So does Z₁ in ROBUST.md, which assumes I1 to I3. Every other result that averages a sum rule at fixed P (NINE, SLIDE, REGGE) should be checked for the same step. In NINE, J2 already limits c(P), but not the growth of A near P = 0. I did not review those files.

### 2. MEDIUM: the pole is partly assumed [H]

Derived (after repair 1): c is at least as singular as R_v/P² on average. So a finite answer, a logarithm, or gluons on a sheet inside a larger flat space are excluded. Assumed (I3): that the singularity is a simple pole. Forms such as ln(1/P²)/P² are not excluded by the proof, only by I3. FORCE.md says this; the RESULTS.md phrase "simple singularities" is fair but easy to miss.

*Better hypothesis.* Near P² = 0 let c be ∫dρ(μ)/(P² + μ) plus something less singular than 1/P², with ρ a finite measure of either sign. Then P²c tends to the weight of ρ at μ = 0. This allows a continuum and infinitely many light species, and a massless state of strength ≥ R_v still follows. "Finitely many poles" is then not needed.

Spin 2 is forced within the hypotheses: with the residue linear in z = t², a t² term needs a state with exactly two units of spin along the exchange direction. The other candidates of that kind, massless fields of mixed symmetry such as the window type (2,2), would enter this polarisation choice (ε₁ ⟂ ε₃) without a singlet part, only through a trace of negative sign. They cannot replace the graviton. FORCE.md should say so in a line; at present "t² means spin 2" is asserted.

### 3. MEDIUM: I2 is a condition on one order of perturbation theory [H, S]

The known arguments for at most quadratic growth concern the full amplitude, not its g⁴ coefficient (2202.08280, abstract and summaries only). A coefficient can grow faster than the full amplitude. Calling I2 "the usual twice-subtracted growth condition" hides this. It holds in the string because the g⁴ term here is a single reggeised closed-string exchange. It is false for gluons coupled to plain Einstein gravity. So I2 already demands that whatever gravity exists is softened at this order. This is an input, not an error.

Also, the bound is about leading coefficients: κ² = K g⁴ + ..., with K ≥ 1/(2¹¹π⁷α'²) as g → 0. As a strict inequality at finite g it is not shown.

### 4. MEDIUM: scope is missing from the headline [H]

RESULTS.md says "Strings force gravity" and gives the bound without saying **ten dimensions, U(N) or SU(N) with N ≥ 4, gluons filling all of space**. These are essential.
- Gluons on a brane of lower dimension in flat space: the exchange is a continuum, not a pole in P². No graviton on the brane and no such bound.
- Four dimensions: only through a volume factor, so no universal number. FORCE.md says this correctly.
- For general compactifications (warped, branes on cycles, intersecting branes) the volume formula does not apply as written.

There is also an irony. A U(N) gauge theory with 16 supercharges in ten dimensions is anomalous as a full theory. The supersymmetric theory that is consistent, SO(32), is outside the literal statement, although the argument carries over.

### 5. MINOR [H]
- *Light states.* "The range t' < λ² involves only the loop of massless particles" is not true for "any other states". It needs finitely many massless species and no other states piling up at zero mass at order g⁴. Add this to I1.
- *Positivity by grid.* Step 2 rests on a numerical grid in `force.py`. A proof takes two lines: P is half the chord √t' on the sphere S⁶ inside R⁷, up to a fixed factor, and a function positive definite in R⁹ stays positive on that sphere. The measure and kernel corrections are O(P²/t'), so they do no harm for t' > Cλ², and energies below Cλ² drop out as λ → 0.
- *Normalisation.* The states are E₁₂/√2 if tr T² = ½. This was reported before (attack67) and is still missing. It does not change the bound, since both sides scale alike.
- *Theorem K.* It lists X1 to X4 only for four-particle trees. X3 (positive norms, ten-dimensional Poincaré invariance, finite levels) does much of the work and should be named in the text.

## Were the four old gaps closed?

| Gap | Closed? |
|---|---|
| Overlapping cuts | Yes. In z = (t − P²/2)² there is one cut and a positive kernel. |
| Growth clause at P² = 0 | Only half. The clause is gone and averaging replaces it, but the averaging needs control near P = 0. That is finding 1. The old clause had hidden it. |
| Missing I3 | Yes, as an open assumption. |
| Higher spin | Yes, once finding 1 is repaired (the same averaged sum rule is used). |

## The constant: correct [C, H]

I rebuilt it from the box with two independent colour flows, dT/T² = dw/(2πα'), and closed exchange e^{−πwα'P²/2}. In units of the bound g⁴/(2¹¹π⁷α'²):

| Case | κ² / bound |
|---|---|
| gluon tower alone | 1 |
| type 0 branes (brane tension lower by √2) | 1, saturated |
| type II D9, U(N) stack, any N | 2 |
| type I, SO(32) | 4 |

The values of the last three rows use standard brane formulas from memory; earlier reviews checked them in papers. The type I factor 4 is 2 from the fermions and 2 from the extra strings of the orientifold. The bound does not depend on N. The share of the gluon tower was recomputed with separate code: the spin structures give 16.00, −16.00, 0.00.

## Other attacks that failed [H]
- *Signs.* In this colour channel one ordering contributes, so Im A is a sum of squares. Fermion pairs, extra gauge groups, strings to other branes and doubly charged particles all add positively. The minus sign of fermion loops concerns the closed tachyon, not this cut.
- *Tadpoles and anomalies.* All single traces vanish for these colours, so the planar strip and the Möbius strip do not enter at order g⁴. No cancellation is needed.
- *Infrared.* The massless cut behaves like ∫θ⁷dθ/θ⁴ and is finite in ten dimensions.
- *Closed tachyon.* Its residue does not depend on t, so it drops out of c.
- *Proposition L.* Any finite set of levels gives Im A = O(t), so the sum rule stays finite. Correct, and it says only that this argument fails.

## Novelty

No earlier version of the bound or of "nothing can cancel it" was found. The search was short, so this is weak evidence. Closest work:
- [2403.07064](https://arxiv.org/abs/2403.07064) [S, parts of the text]: one-loop open-string amplitudes at high energy. Section 5.4 is "Graviton exchange in the non-planar diagram", with growth of intercept 2 and the closed-string slope. This is the mechanism of step 4. **Not cited in FORCE.md; it must be.**
- [2606.09980](https://arxiv.org/abs/2606.09980) [S, discussion section]: bootstrap of ten-dimensional gluons at tree level. It says the ratio of gauge and gravitational strength is the interesting quantity and is not isolated by its bounds. **Cite it.** It makes the question timely, and Theorem I answers a different, one-loop version.
- [2202.08280](https://arxiv.org/abs/2202.08280): growth bounds at fixed and at averaged momentum transfer. Cite for I2.
- [2411.04857](https://arxiv.org/abs/2411.04857) [S, parts]: assumes gravity and tree-level completion. Already cited, and described correctly.
- [2305.10058](https://arxiv.org/abs/2305.10058) [search summary only]: "gravitational positivity bounds", which also weigh loops against graviton exchange and give lower limits on *gauge* couplings. The nearest weak-gravity-type relative. Cite it.

That open-string loops contain the graviton, and the constant, are textbook. New are the use of positivity and the word "at least".

## Not checked
- Theorems 43 and F were taken as given.
- `disc.py` was not rerun. Its numbers were taken from the earlier report.
- Positivity in the counterexample was tested on a grid of energies and spins; only the first term has a full argument.
- The mixed-symmetry remark in finding 2 is a hand argument.
- Papers were read in part or as summaries. Books were not available.

## Scores (10 Nobel; 8-9 field-defining; 6-7 strong top-venue; 4-5 solid; 1-3 incremental)

- **Overall: 4 as written, 5 with the repair of finding 1.** A clean idea with a correct number. The input is very strong (the trees are those of the superstring), and every output is a known fact of string theory.
- **Novelty: 4.5.** The positivity step and the inequality look new. The pole, its size and its growth are known.
