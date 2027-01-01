# Hostile review of FORCE.md (H, I, J) and TWOLEGS.md (F)

Scripts (nothing imported from `tendim/`): `disc.py` (forward discontinuity of the tower from open-string levels only, about 1 to 2 minutes per five energies), `misc.py` (the rest, seconds). Theorems 34, 35, 39, 40, 43 are taken as given.
**V** = verified here by code, **H** = argued by hand here, **S** = only suspected.

**No fatal error.** Theorem I's core survives a real numerical test. As written, its proof has three gaps in steps 1 and 4 (one more in the hypotheses). All can be repaired, and the repaired version is *stronger*: the clause of I2 at P² = 0 can go, and the bound κ² ≥ g⁴/(2¹¹π⁷α'²) follows without Theorem J's assumptions. TWOLEGS step 3 (w = 0) is right.

## 1. Theorem I

**1.1 Colour: SURVIVES (H).** All single traces and tr(T1T3)tr(T2T4), tr(T1T4)tr(T2T3) vanish; only tr(12)tr(34) = 1 is left. In 1 + 4 the two-string states carry E14 and E32. The one tree that contributes is A(1, Y, 4, X), with 1 and 4 *not* adjacent, so the discontinuity is Σ|A(1,Y,4,X)|², one ordering, no interference sign. Same in the u channel. These colours are never Cartan, so U(N) against SU(N) does not matter in this cut. COSMETIC: say which ordering enters. COSMETIC: massive tower states fill U(N) even if the massless group is SU(N).

**1.2 Discontinuity of the tower: SURVIVES (V).** `disc.py` cuts the loop, projects on integer level pairs (n, m), integrates over the phase space of D = 10 and sums. No closed-channel input. Tests passed: half-integer levels cancel; the integrand of every level pair is positive at every angle; bosons plus one fermion tower give a constant bracket at all points.

Im A(0,S)/S², α' = 1:

| S | 0.5 | 1.5 | 3.5 | 5.5 | 7.5 | 9.5 | 12.5 | predicted S → ∞ |
|---|---|---|---|---|---|---|---|---|
| tower alone (v) | .0240 | .0414 | .0434 | .0437 | .0436 | .0434 | .0431 | 1/(8π) = .0398 |
| v + one fermion tower | .0387 | .0648 | .0703 | .0728 | .0742 | .0750 | .0758 | 1/(4π) = .0796 |

The prediction uses the residue of the closed-channel pole and one dispersion relation, so this tests the logic of step 3 and the size of the pole. The tower alone is flat to 1.5% from S = 3.5 to 12.5: Im A ∝ S², and ∫dS Im A/S³ diverges logarithmically. The remaining 8% (v) and 5% (v + s) have the size of subleading trajectories. I did not extrapolate them to zero, so the asymptotic constant is supported, not proved.

**1.3 Growth of A_v at complex t and the tachyon: SURVIVES, but the text skips a step (H).** For the bosons alone the q integral converges only for α'P² > 2. For 0 < α'P² < 2, A_v is a continuation past the tachyon pole. This is harmless: the residue there does not depend on t, so c_v has no pole at α'P² = 2; the tachyon trajectory is t^{1−α'P²/2}; so the dispersive integral converges for all P² > 0 and is the continuation of c_v. The note must say this. The bound for complex t is asserted, not shown (WRONG DETAIL, standard).

**1.4 No point between the cuts: GAP, repaired (H).** Massless intermediate states give cuts t ≥ 0 and u ≥ 0, that is t ≤ P². For P² > 0 they *overlap* on [0, P²]; at P² = 0 they touch. The "fixed point t₀ between the cuts" of step 1 does not exist, and with t₀ off the axis 1/(t'−t₀)³ is not positive.
*Repair.* A is even in x = t − P²/2 for these polarisations. Use z = x², cut z ≥ 0, and define c = [A(z₁) − A(z₂)]/(z₁ − z₂) at z₁ = −μ₁², z₂ = −μ₂². I2 is o(z), so c = (1/π)∫dz' Im A/((z'+μ₁²)(z'+μ₂²)), a positive kernel, regular at t' = 0. Everything else goes through.

**1.5 Cauchy-Schwarz: SURVIVES (H).** For t' ≥ P² the final state is the initial one rotated in the scattering plane. The polarisations are orthogonal to the plane and do not turn, so both forward factors are equal. Only |c_v| → ∞ is needed, not its sign.

**1.6 Infrared, D = 10: SURVIVES (H, V).** The forward cut goes like ∫dθ sin⁷θ/θ⁴ at the massless level, finite. For massive X or Y the exchanged variable stays ≤ 0, so no pole is crossed. Im A ~ S³ at small S. The cut in P² opens like P⁶.

**1.7 The clause of I2 at P² = 0: GAP in substance, repaired (H; positivity V).** Since Im A(0,t) ≥ (about 0.04)t² from the tower alone, "A(0,t) is finite and o(t²)" is false at once. So the clause simply forbids the alternative "finite at P² = 0, but growing like t²". For P² > 0 the other states' contributions are not positive, so the text does not exclude that they cancel the divergence. This is the closest the theorem comes to putting the answer in. It is not needed:
- Fix ε₁, ε₄. The scattering directions then form S⁶, and Im A(P²,t') is a sum of SO(7) Gegenbauer functions with non-negative weights.
- Average c(P²) over P < λ with weight P⁵dP φ(P/λ), φ(r) = (1−r)⁷(1+7r). This function is positive definite in R⁹ and its transform is bounded below and above by (1+b)^{−12}. Factors 1 + O(P²/t') from the measure and the kernel do not change this for t' ≥ Cλ², and t' < Cλ² contributes nothing as λ → 0.
- Then every partial wave enters with a positive weight. `misc.py` finds this for t'/λ² = 1.5 to 10⁴ and impact parameters up to 24/λ.
- So the average of c is at least that of c_v, which grows like 1/λ². **With I2 at small P² > 0 only, c must blow up like 1/P² at least.**

**1.8 A stronger result the note misses (H, given 1.7).** If the singularity is a simple pole R t²/P², the same inequality gives R ≥ R_v. So **κ² ≥ g⁴/(2¹¹π⁷α'²)** from Theorem 43, unitarity and I2 alone, for the sum over massless spin-2 exchanges. (R_X), Theorem F and spin-statistics are not needed. This is worth more than the present Theorem J.

**1.9 Which singularities are allowed: GAP in the hypotheses.** "At order g⁴ the singularities in P² are poles of single particles and the two-string cut" is an assumption about the full theory and is missing from I0 to I2. Add **I3**: *near P² = 0, A is a sum of finitely many simple poles plus terms less singular than 1/P²*. What it excludes, or what 1.7 already excludes (H):
- softer behaviour, such as log P² or P^{d−2} from a graviton moving in extra dimensions: excluded by 1.7;
- a continuum of closed states reaching down to zero mass, with a Stieltjes form: P²c → R ≥ R_v > 0 forces a discrete massless state;
- cancellation by other states: excluded by positivity;
- infinitely many massless species, double poles, essential singularities: excluded only by I3.

**1.10 "Faster than t² would violate I2 at small P² > 0": GAP, repaired (H).** A limit is exchanged. z²/(P²(1 − P²z)^{3/2}), z = t², is o(t²) at every P² > 0 and still has residue t⁴ at P² = 0. (It fails positivity.)
*Repair.* Let c₄ be the next coefficient in z. By positivity the averages obey c₂ ≥ Λ²c₄ − finite, for every Λ. If c₄ had a pole, c₂ would be more singular than 1/P², against I3. So the residue is at most t², and by 1.7 at least t². Spin 2 follows.

**1.11 Is I2 circular?** Not at P² > 0: there it is the usual twice-subtracted assumption, and it only forbids removing the pole by hand (t²/P² is not o(t²)). The clause at P² = 0 is close to circular; drop it. For pure Yang-Mills the cut grows like t³ (V at small S), so I2 excludes that branch, as the note says.

**1.12 Massless coefficients: SURVIVES (V).** Own q-expansion with exact averages at a = 4, 6, 8: ν = 3, 4, 2 agree with the formulas behind the table to eight digits. H: the continuation to a = 0 is ±16a₁₃², and 0 for ν = 2.

## 2. Theorem J: SURVIVES as mathematics

- **Value (H, V).** With E12 normalised as a unit-charge field, K = S², and the loop is g⁴K∫d¹⁰p/(2π)¹⁰ over four propagators. My loop has π⁻⁵ in place of (2π)⁻¹⁰ and pole S²/(π²α'P²) for n = 2. The ratio g⁴/(2¹⁰π⁵) gives κ² = g⁴/(2¹⁰π⁷α'²). Scalar-like exchange is κ²s²/P² with κ² = 8πG. It equals Polchinski's relation with g² = 2g_D².
- **n/2 (H).** v alone is ½(ν=3) − ½(ν=2), a fermion tower is −½(ν=4). Each gives ½·16a₁₃².
- **Type 0 (read in hep-th/9902196).** Type 0 brane tension is 1/√2 of type II. With g_D² ∝ 1/T (S: same quadratic term of the brane action) g_D⁴ doubles at fixed κ, so κ² is half. This confirms n = 1. It can now be cited instead of "as far as we remember".
- WRONG DETAIL: "n towers per entry" must be an average. In the U(32) theory an entry carries bosons or fermions, not both. A strength that depended on the entry would contradict universal coupling.
- COSMETIC: the pole fixes the *sum* over massless spin-2 exchanges.
- The hypotheses are much heavier than needed for the lower bound (1.8).

## 3. Theorem H

- **Part 1: SURVIVES (H).** Slots inside C have no pole at P_C², because C is then not a planar channel. The two slots at its ends keep it. Residue sums over states are separated by varying the inside of C.
- **Step 1: SURVIVES, small GAP.** X need not be composite: the channel {1, X, i, j} on the pole X' is enough. The channel {1ijk} at zero mass has only the gluon. After crossing, s_{1ijk} = 0 is solved for k, so the short invariants stay free. But the regularity clause "is that of (R)", which speaks of *vanishing* channels. Here one channel is *massive*. Repair: extend the clause to s_{1B} on a mass shell.
- **Step 2: SURVIVES (H).** The blocks (C, X, i) and (X, i, j) share only σ_X, σ_i, s_Xi. The functions may depend on the mass and species of X. The text should say so; later steps allow it.
- **Step 3: SURVIVES (H).** Six points with fixed masses have nine invariants: four free σ and five neighbouring s. No Gram condition in D = 10. X and X' are not neighbours in this ring, as needed.
- **Step 4: SURVIVES (H).** Only slot 1 loses the pole at s₂₃ = 0. Slots 0 and 2 stay independent and keep their values, so the GL(2) frame is the same. By step 3 nothing depends on s₂₃, so no regularity question arises.
- **Step 5: SURVIVES (H).** At fixed σ' the equation fixes z_± for all arguments: z_± = C_±e^{∓iκσ}, and z'_± = C_±e^{±iκσ'}.
- **Step 6: SURVIVES** given "opposite strength at its two edges". That clause does real work: it sets C_± = 1. It must hold as a matrix if X has degenerate partners.
- **Honesty.** (R_X) is (R) again, for legs about which gluon trees say nothing. H turns "monodromy for all legs" into "the count for all legs". It is Theorem 39 with two massive legs, not a derivation from gluon data. The summary's "same kind of rule" is fair. "A consequence of counting, growth, positivity and Poincaré invariance" should add "and opposite coupling at the two edges".

## 4. TWOLEGS (Theorem F)

- **Contact term c₀ + c₁a: SURVIVES (H), hidden condition.** b is already of order v·w, so the finite part of A(X21X') is needed only at v = w = 0. There its poles have residues built from products of A's. The sum over poles needs subtractions, but these are a universal linear function of a. By X4 the unknown rest is linear. This needs X4 for *complex* a away from the poles; X4 does not say so (terms like sin²πa). WRONG DETAIL. The rest commutes with the A's by Jacobi.
- **Bracket coefficients: SURVIVES (V, H).** −½(m+3n), −(m−n) and the antisymmetric part −½mnJ, from the step-2 formula in matrix form, error 2e-12. The D terms ¼(m−n), ½(m−n) by hand. T antisymmetric with T' symmetric also gives an antisymmetric label, but without an m³ term, so reading off m³ is clean.
- **Dong's lemma: SURVIVES (H).** Locality is one condition for each fixed M: a polynomial in m of bounded degree. It holds at M = 0 separately, and at m = 0, where R₀ of a traceless label is 0. The truncation condition holds because energies are bounded below. s + ½D and D − 2s are coefficient fields; s and D are fixed linear combinations, with s₀, D₀ *defined* by them. No soft limit of s is needed.
- **[s, s] polynomial, so E = 0: SURVIVES (H).** m(M−m)p(m) has degree at least 2 unless p = 0. This also works at M = 0, for any bracket of degree at most 3 in m. So the soft-limit form at M = 0 is not critical.
- **Counterexample attempts: all fail (H).** (i) S as weight-1 currents: the first bracket forces D = −2s, the second then has −2(m−n)S_M/M, not local unless S = 0. (ii) w ≠ 0 with S ≠ 0: [s_m, s_−m] ∝ w/m, not polynomial. (iii) w ≠ 0 with S = 0: the bracket itself is w times m times the identity, so w = 0.
- **S = 0: SURVIVES (H).** S_m† = ±S_−m, all commute, S_m is normal and nilpotent on each vector, and norms are positive.
- **Step 4: SURVIVES (H).** The determinant 4n³h²(8h − 5n) is right. h ≥ 0 comes from unitarity.
- **Step 5: SURVIVES (H), terse.** The Christoffel solution is unique. The commutant of so(7)₁ in so(8)₁ is one Majorana fermion. Mixing v with s or c is excluded because 7 + 1 and 8 share no so(7) representation; o has other masses. The factor ½ from [L_m, ψ₀] kills the odd part. Λ' commutes with the A's, so it is the same at all levels, and M² varies: Σ = 0, Λ' = 0.
- **What is left as input:** X1 for all legs, X3 and X4. Physically F says: ten-dimensional open strings with the gluons' monodromy at both edges are the four known sectors. That is a clean classification, and the answer is the expected one.

## 5. Honesty and prior work (short search; mostly abstracts and search summaries)

- No earlier version found of Theorem I, or of H for massive legs. Not exhaustive.
- **Must be cited:** arXiv:2411.04857 (coloured particles and gravity; twice-subtracted sum rules, massless spin 2 must be a singlet, graviton pole matched to the UV spectrum). There gravity is *assumed* at tree level, so it is close in method, not the same. arXiv:2102.08951 for smeared positive functionals, the method of the repair in 1.7. arXiv:2212.08001 for a graviton pole produced by the Regge region of a sum rule, which is the mechanism of step 3.
- arXiv:2310.10710 already bootstraps the open string from monodromy and unitarity at four points. arXiv:2512.11955 is the opposite direction (gravity implies a complete charged spectrum).
- "Closed strings and the graviton must appear in open-string loops by unitarity" is Lovelace's point and textbook material. New is only that *no other states can cancel it*, by positivity. The summary should say that.
- OVERCLAIM: "does not use a worldsheet". No worldsheet is assumed, but Theorem 43 makes the trees the superstring's, and A_v is the known annulus. The surprise is in Theorem 43 and in positivity, not in the pole.
- OVERCLAIM: "The gluon trees force gravity". Write: gluon trees, one-loop unitarity, twice-subtracted growth, and simple singularities at P² = 0. D = 10 is also essential.
- The list "What is assumed" omits I3 (1.9), the overlapping cuts (1.4) and complex a in X4.

## Ratings

- (a) Theorem I: **4.5** as written, **5 to 5.5** with 1.4, 1.7 to 1.10 written out and the bound on κ² included.
- (b) Theorem H: **3 to 3.5**. Correct, close to Theorem 39.
- (c) Theorem F: **4 to 4.5**. Correct as far as I can tell; the classification is neat and unsurprising.
- (d) Whole chain: **5**, **5.5** with the repaired Theorem I. (R) for all n, complex growth and (R_X) are strong inputs, and all outputs are known theories. A 6 would need the repaired Theorem I with weaker tree input, or a prediction not known from string theory.

## Fix first
1. Replace step 1 by the z = x² sum rule (1.4).
2. Drop the P² = 0 clause and use the averaged functional (1.7). Add I3 (1.9) and the c₂ against c₄ argument (1.10).
3. State κ² ≥ g⁴/(2¹¹π⁷α'²) as part of Theorem I.
4. Say why the tachyon at P² > 0 is harmless (1.3).
5. Extend the regularity clause of (R_X) to massive channels; ask X4 for complex a.
6. Cite the papers of section 5 and the type 0 tension.

## Process
No existing file was edited. One PDF (hep-th/9902196) was read with `pdftotext` from the session's tool folder outside the project. An advisor consultation timed out, so nothing here rests on a second opinion.
