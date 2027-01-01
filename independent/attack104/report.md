# Hostile review of three repairs: Theorem 35 (D = 4), Theorem 43 (no slope), Theorem I (new I2)

Marks: **[C]** computed here (`python -B -X utf8 check.py`, a few seconds), **[H]** by hand, **[S]** read in a source.

## Verdict

- **Theorem 35, D = 4: the repair holds.** Five gluons do remove the F³ term.
- **Theorem 43: the repair holds.** The slope is not an input.
- **Theorem I: the repair excludes the counterexample, and the main step now works. The proof is not yet complete.** It also needs the new growth clause for the loop of the bosonic tower alone, which is neither assumed nor shown. That the full superstring loop obeys the clause is only asserted. Both are plausible; neither is established.

One knock-on edit is wrong: attached to the four-dimensional case in SLIDE.md, the new clause contradicts the conclusion there. I found no counterexample. None of the repairs justifies a higher rating than before.

## Findings, most severe first

### 1. SERIOUS gap, probably repairable: that the string obeys the new I2 is asserted, not shown [H]
- **Where:** FORCE.md, I2: "The string has C ∝ 1/P²". No derivation or source is given.
- **Why it matters twice.** (a) If it failed, the theorem would exclude the string. (b) Steps 3 and 4 use the bosonic tower's own amplitude A_v. Its sum rule is extended to small P "by continuation" at each P, but step 3 compares averages. So A_v needs the exchange of average and energy integral too, and this step is missing.
- **What is easy.** For bosons and fermions together, on the line t = P²/2 + iy, the modulus of the loop integrand does not depend on y apart from the prefactor t². So |A|/y² is at most a function of P that behaves like 1/P². (The two-gluon cut at the open end needs separate treatment; it is mild in D = 10.)
- **Where that argument fails.** For the bosonic tower alone the closed tachyon makes the integral of the modulus diverge at small P. A_v is then defined only by continuation. The tachyon part must be split off first and its growth, of lower order according to the file, bounded separately. This is exactly the A_v of steps 3 and 4, and also the type 0 case that saturates the bound.
- **What else remains.** Directions away from that line, above all near the real axis. Sketch: |Im A(P, t)| ≤ Im A(0, t) by positivity, and Im A(0, t) ≤ K t² is seen in the level sums quoted in FORCE.md, up to α't = 12.5. A subtracted dispersion relation then carries the 1/P² bound to other directions, up to a logarithm at the real axis that is integrable along the arc.
- **Repair:** state the string's compliance as expected from its Regge behaviour, or prove it along these lines. Ask in I2 only for a bound on |A| averaged over arcs; the proof needs no more.

### 2. MODERATE: in d = 4 the new growth clause contradicts the theorem that uses it [H]
- **Where:** SLIDE.md, M4, stated for 4 ≤ d ≤ 9 with "control near P = 0 in the measure of the average used here". REGGE.md (Theorems LL and KK) assumes "M1 to M4 with d = 4" and averages with the measure P dP.
- **What:** the clause then reads ∫₀ C(P) P dP finite. A massless graviton gives C ≥ κ²/P², and this integral diverges. So, read this way, M4 forbids the graviton that JJ (d = 4), LL and KK conclude, and it is false for the string on a torus. The hypotheses are then contradictory and the theorems empty. (SLIDE itself uses no average in d = 4, so there the phrase has no clear meaning.)
- **Not damaged:** the d = 4 proofs do not need the clause. SLIDE uses c(P) at P > 0 with M5. LL exchanges average and integral only for x > 0, with a bound of its own. KK uses positivity at P = 0.
- **Repair:** in M4 ask for the clause only for d ≥ 5. For d = 4 keep growth at each fixed P > 0. The measures P^{d−3} for d = 5 to 8, and P⁴ for d = 9, are integrable against 1/P², so there it is fine.

### 3. MINOR: the weaker growth condition of Theorem 43 is not fully stated [H]
"O(z^b) with some b < 2 for small s_12 > 0" replaces only one of three clauses. The statement should say:
- b is one number for all 0 < s_12 < δ. If b may approach 2 as s_12 → 0, the argument fails.
- The power bound in the half-plane and the finite order in the strip are still assumed, at the same small s_12.
- All of it holds for the ordering (2, 1) with z → −z, for both null directions, for every adjacent pair and all polarisations.

The same argument removes the slope from Theorem 35 and from the softness condition in Theorem 59; both still state it.

### 4. MINOR: the short lists of assumptions are nearly complete [H]
Theorem 43 is complete by reference to N2, M4 and (R). The paragraph on hidden assumptions and `RESULTS.md` still leave out:
- simple poles only, at real masses (real poles are used to exclude complex κ²);
- the power bound and finite order at complex z. This is what excludes the string times (1 + c sin sin sin);
- for n ≥ 5 the growth region has no real Lorentzian momenta;
- reflection and one regular rule for the coefficients (one of the two texts omits each).

### 5. MINOR: gaps in the text of the five-gluon step [H]
The step is right, but a reader must supply two things:
- *Non-planar poles.* Other orderings do have poles at [13] = 0 and [14] = 0 with this residue [C]. That F⁻¹ does not carry them into B(12345) must be said. Reason: F depends on the s_ij only, and on s_13 = 0 it maps the residue vector of any solution of the relations to F₄ times that vector, as it does for Yang-Mills. In formulas, the entry F^(32) contains a factor s_13.
- *The three-point factor* is "finite" only after the factor ⟨12⟩ of s_12 is taken into account, and it has a pole in the momentum fraction of leg 1. That pole is cancelled by [15]. At generic fractions it does not matter.

### 6. MINOR: Theorem I, loose ends [H]
- *Step 6* subtracts "a finite part" at low energy. That needs the averaged Im A at fixed energy to stay bounded as λ → 0, i.e. no total cross-section that diverges like 1/P². I2 speaks only of |t| ≥ t₀. It follows if residues at P² = 0 are polynomials in t (factorisation). Say so.
- *Mixed-symmetry fields* (raised in attack101) are still not mentioned in "t² means spin 2".
- GROUP.md, G3 asks I1 "for every pair of factors". But I1 says that all pairs of gluon-tower strings appear as intermediate states, which is false between two factors. Ask only for unitarity there.

## A. Theorem 35, D = 4: attacks that failed

| Attack | Result |
|---|---|
| Other poles of B_5(−++++) | All ten pairs, both branches, both internal helicities were listed. In the ordering 12345 only [12] and [15] survive. Three-particle channels are the same as two-particle ones at n = 5 [C] |
| Poles where all λ are parallel | At n = 4 this locus has codimension 1, which is why F³ survives there. At n = 5 it has codimension 2, so no pole can sit on it alone [C, H] |
| Normality | The variety has dimension 16. The Jacobian drops rank only if all λ are parallel and all λ̃ are parallel, codimension 5. A complete intersection with this is normal, and as a cone it is connected, so irreducible. Regular in codimension one then implies regular [C for ranks, H] |
| Does the residue really diverge? | On explicit points of [12] = 0: as ε → ε/10, [15] and the three-point factor change by a factor 1.0000 and Δ₄ by 10.0000. The points are smooth, momentum is conserved and all spinors stay finite [C] |
| Mirror case | Exchange λ and λ̃. The gluon vertex, F and the variety are symmetric [H] |
| Circularity | Step 2 at n = 5 does not use n = 4. Step 3 at n = 5 uses only the residues with the unknown c. After c = 0 the five-gluon argument runs as for higher n [H] |
| n > 5 | Needs only Δ₄ = 0 and the induction. The orbit of leg rotations has dimension 8 and contains the scaling of one leg [C] |

The vertex without F³ is essential: with it B_5 would have poles at [34] = 0 and [45] = 0, and the argument stops. So the result says that a four-gluon F³ term needs an F³ vertex. That is expected.

## B. Theorem 43: attacks that failed

- *Polarisations.* F depends on the s_ij only, so the growth of F⁻¹ is the same for all of them [H].
- *Growth of F⁻¹.* At n = 5 and s_12 = 0.051, F⁻¹ grows as z^0.0510 for arg z = 0, 1.2 and 1.5, and det F as z^−0.102, as predicted [C]. No uniformity in the momenta is needed: the argument uses one boost orbit at a time. In the half-plane Re z ≥ a the Γ arguments have positive real part, so F and det F have no poles or zeros there. In the strip the shift argument is unchanged, because it does not contain the slope [H].
- *Left side.* The BCJ matrix from (2, 1, σ, n) to (1, 2, σ, n) is O(1) for z → −∞, so the powers are not raised [H].
- *Small s_12.* In the region used s_12 is the sum of the positive s_ij with 3 ≤ i < j ≤ n. Scaling all momenta makes it small, and the region is open [H].
- *From an open set to everywhere.* The Laurent coefficients of Δ are contour integrals of a holomorphic function, hence holomorphic in momenta and boost plane on an irreducible space. Vanishing on an open set is enough. For n = 4 one stays at s_12 ≠ 0 [H].
- *Other clauses.* "Bounded by a power" and "finite order" do not contain the slope. The case κ = 0 has no F, and b < 2 is enough. Other κ² are excluded without growth [H].
- *Counterexamples.* Heterotic single traces: poles in non-planar channels, excluded by N2 and by nothing else in the short list. Bosonic string and (DF)² + YM: tachyon and F³. String × (1 + c stu): grows as z^(3 − s_12) (2.95 at s_12 = 0.05, 1.50 at 1.5), excluded at small s_12, though it would pass a bound asked only at s_12 > 1. The new clause must therefore be asked at small s_12, as it is [H, C].

## C. Theorem I: attacks that failed

- *The exchange.* Close the contour for each P at the same energy T instead of the same z, that is at radius (T − P²/2)². The arc is at most const × C(P) and tends to 0 at each P > 0. Dominated convergence with P⁵dP finishes the step. The upper limit of the energy integral is then the same for all P, so positivity can be used under the integral [H].
- *Positivity.* With the exact kernel, for t' from λ² to 3000 λ² and z₁, z₂ from very small to very large, all tested SO(7) waves have positive weight; the smallest scaled value is 8.5·10⁻⁴ [C]. This is a grid, not a proof. For t' above a multiple of λ² a short argument exists.
- *The counterexample.* It is excluded, and the clause is sharp for this family. Strength that grows like t²L^a e^{−LP²/2} with L = ln t has C ∝ P^{−2a}. What is left at the upper end after averaging goes to 0 for a < 3 and stays constant at a = 3 [C]. The example has a = 3.
- *Is the clause the answer in disguise?* No. It allows C ∝ 1/P² and also up to almost P⁻⁶. It is an extra input, though, with no derivation from first principles.
- *The light-state clause* is enough: energies below λ² drop out because the energy weight itself vanishes there.
- *Weakened I3* (a measure of light states plus less singular terms) works: P²c tends to the weight at zero mass, by dominated convergence.

**Uses elsewhere** [H]:

| Place | Stands? |
|---|---|
| NINE.md J1 (d = 9, measure P⁴; also d = 8, P³) | Yes. The string's loop alone has 1/P, with a graviton 1/P². Both are integrable |
| SLIDE.md M4, d = 5 to 9 | Yes |
| SLIDE.md M4, d = 4, and REGGE.md LL, KK | Not as worded, finding 2. The proofs stand with the old clause |
| ROBUST.md Z₁ | Yes, given finding 1 for the tower |
| ROBUST.md Z | Yes. It works at P = 0, no average |
| GROUP.md step 6 | Yes. Im A = 0 there, so c = 0 at each P. Only the wording of G3 is off |
| FORCE.md Theorem K, EXCHANGE.md corollary | Yes, both name I2 |

## Novelty (short search, 30 December 2026)

- [1402.6356](https://arxiv.org/abs/1402.6356) and [1310.5942](https://arxiv.org/abs/1310.5942) [S, abstracts only]: nothing there conflicts with how the file cites them. The claims about section 5 of the first, and about (ε·k)^n terms in the second, were not verified here.
- [2612.00152](https://arxiv.org/abs/2612.00152) [S, abstract]: the N-point open-string integral from zeros, monotonicity and four-point softness. It competes for the headline "all n from axioms". It does not use counting of relations; whether it treats gluons is not said in the abstract.
- [2310.10710](https://arxiv.org/abs/2310.10710), [2605.11084](https://arxiv.org/abs/2605.11084), [2601.11705](https://arxiv.org/abs/2601.11705), [2603.04485](https://arxiv.org/abs/2603.04485) [search summaries]: four points, six-point numerics, or constraints from factorisation. None has Theorem 35 or 43. The last is worth a look as a relative of the five-gluon step.
- Theorem I: [2202.08280](https://arxiv.org/abs/2202.08280) [S, abstract] has growth bounds at fixed and at smeared momentum transfer, the natural frame for the new clause. [2502.10375](https://arxiv.org/abs/2502.10375) [search summary] bounds the gravitational coupling from above, the opposite direction. No earlier lower bound was found.

The search was short, so "not found" is weak evidence.

## Scores (10 Nobel; 8-9 field-defining; 6-7 strong top venue; 4-5 solid; 1-3 incremental)

| | Overall | Novelty | What would raise it |
|---|---|---|---|
| Theorem 35 | 5 | 4.5 | Monodromy derived rather than assumed; matter exchange at massless poles allowed for all n; the F³ vertex excluded rather than assumed |
| Theorem 43 | 5.5 | 5 | (R) for a few n, or from a physical principle; growth only in physical kinematics; the heterotic branch solved for all n |
| Theorem I | 4.5 (5 once finding 1 is closed) | 4.5 | The growth clause proved for the string and for the bosonic tower alone, and motivated in general; trees from weaker input; a consequence not known from string theory |

`RESULTS.md` and MULTIPARTICLE.md say Theorem 43 is "about 6" with the two improvements. I do not agree. Dropping the slope is a real but small gain, since (R) and growth at unphysical momenta still carry the theorem.

## Not checked
- The quoted facts L1 to L3 beyond n = 5, Lemma A, and Theorems 39 and 40, which were only read.
- The growth of F⁻¹ by computation for n ≥ 6 and inside the strip.
- I2 for the string near the real axis, and for the bosonic tower alone (finding 1).
- The constant in Theorem I and the level sums; taken from earlier reviews.
- Positivity for all partial waves at t' near λ² (grid only).
- REGGE.md, NINE.md, SLIDE.md and GROUP.md beyond the steps that use I2.
- Full texts of the papers.
- This review comes from the same kind of source as earlier ones, so it is not fully independent.
