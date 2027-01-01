# Hostile review of LIFT.md: Lemma L, Theorem AD, Theorem AC (saved text)

The file read (165 lines, 21396 bytes) contains Theorem AD, Theorem AC and the proof of Lemma L. Line numbers refer to it.

| | verdict |
|---|---|
| Lemma L | holds with repairs (the statement of R and R₁ needs a word; the proof is right) |
| Theorem AD | holds with repairs, given Theorems V and F and the irreducibility of the momentum varieties |
| Theorem AC | holds with the same repair of R and R₁ |

No fatal error.

## Findings

**1. The sign conditions of R and R₁ are misstated (lines 16, 17). SERIOUS as stated for R₁, minor for R; both repaired by wording.**
 - *R.* C_b are "the partial sums, over the other legs in their order", and all of them must be positive. The sum over all other legs is always zero, because their total momentum is −P and P·q = 0 (`slopes.py`). Read literally the set is empty. The case n = 4 and the lemma (r = 1, …, m − 1, line 93) show that proper partial sums are meant.
 - *R₁.* "The same" fails also for proper sums. With leg 1 next to i+1 the first sum is c_1 = 0, next to i the last proper one is 0. So exactly the slots of the hard part of step 3 are excluded, and for leg 1 between i and i+1 the order is not defined. As stated R₁ says nothing about three slots that Theorem AC needs.
 - *Repair:* R: "over the first r of the other legs, 1 ≤ r ≤ n − 3". R₁: "over the legs other than 1, i, i+1, in their order, the full sum excluded". With this R's set is not empty (600 of 600 random real samples, n = 4 to 6, massless and massive legs).

**2. MINOR. AD step 1, last sentence (line 38).** For Δ(Y, Z', g, X_1) the residue is A(Y,Z',U) A(U,g,X_1). If Y and U are both orthogonal to 𝒯, the first factor is not known by induction. It is the *second* that vanishes, by the definition of 𝒯. So "in the same way" is not accurate, and "X_1 and Y are arbitrary" is not the reason (Y may be orthogonal, X_1 not).
*Repair:* delete the sentence. The claim for (X_1, X_2, Y) with all X_1, X_2 in 𝒯 contains the other cyclic order by exchanging the names X_1 and X_2. The main tree Δ(X_1, Z', g, Y) uses only this order in its induction. (Or give the reason above. The step is true either way.)

**3. MINOR. AD step 2 (line 40).** The induction must include trees with one leg Y orthogonal to 𝒯, as step 1 does. A pole with U orthogonal to 𝒯 always has a side whose other legs are all in 𝒯, and that factor is zero. The text says only "agree with the string's by induction". AC, step 1 (m ≥ 3) has the argument. *Repair:* one sentence.

**4. MINOR. Lemma L, step 3, leg 1 next to i+1 (lines 116-118).**
 - The region τ_1 small, t not small is not mentioned. It is O(e^{−δ|z|}), because S·u contains z t C.
 - The bound needs Λ > 0 and Λ₁ > 0. Say that the thresholds include this.

**5. MINOR. Lemma L, the missing slot (line 122).** The relation is legitimate and not circular: it is a contour identity on the disk, and in AC the lemma is only used to show that the hypotheses are not empty. AD uses R only. But "for any external states of the string" should be "for states of 𝒯": the phases are e^{iπs_1j} without extra signs because these vertex operators are mutually bosonic with integer exponents. Add a reference (1910.08514 is already cited in TWOLEGS.md).

**6. MINOR. Headlines.**
 - LIFT.md line 5 and the RESULTS.md entry leave out X4. Falloff is not enough: X4 has growth at most a^{1−b} *uniformly near b = 0*, and Theorem F needs it. "Ordinary Regge falloff for any number of particles" suggests falloff only. Say "and a growth condition at small momentum transfer for four particles". D = 10 and positive norms should also be in the RESULTS entry.
 - RESULTS.md says "Refereed: correct with repairs, 5.5/10" of a text that had not been seen. It is disclosed, but should be updated with this report.
 - "No relation and no exponential rate is assumed above four particles" is correct, together with the stated fact that C covers all of 𝒯.
 - Table, line 49: add that the gluons fill ten flat dimensions.

**7. MINOR. "The momentum varieties are taken to be irreducible" (line 23)** is an assumption of both theorems and belongs in Weak points. It is expected (level sets of quadrics in D = 10), but not proved.

**8. MINOR (gap with a short repair). AD step 0: "𝒯 is one copy of the sector v" is asserted before the equal-mass couplings are known (line 31).** Theorem F gives copies of v on which its operators act trivially, but these operators change the level. 𝒯 is closed under *all* gluon couplings, and an equal-mass coupling (X1|Y') could lead into a second copy.
*Repair, by the same argument:* take X in the first copy and X' in the second, with string tree zero. A pole in a at a level different from those of X and X' needs a state in both copies. So F₁₂ has at most two poles, and the zero count gives F₁₂ = 0. For X' at another level than X the residue at the level of X is Σ_Y (X1|Y)(Y|2X') = 0, and nondegeneracy in the second copy gives (X1|Y) = 0 for all Y there. So 𝒯 is one copy. Two sentences are enough.

## Lemma L, checked line by line

| step | result |
|---|---|
| exponents | y_r = ∏_{s≥r} x_s and y_q − y_r = y_q(1 − x_r…x_{q−1}) give S_s = Σ_{r≤s} σ_r + Σ_{r<q≤s} s_rq + integer. The second part is fixed. Correct |
| Laurent polynomial | Correct. Every state has a representative e^{−φ}V or its matter partner G_{−1/2}V. Two legs in picture −1 give 1/(y − y'), all others matter correlators with integer powers. The leg at ∞ gives polynomials. The boosted polarisations and momenta give powers of z bounded by the states |
| poles and channels | S_r = −k: channel {i+1, b_1…b_r}. α-blocks: fixed channels. Full block, only in t: Λ = 0, −1, …, channel {i, i+1}. Correct |
| Λ | m − 1 + Σα, with Σ s_rq = P² − Σp_b² and P² = s_{i,i+1} + p_i² + p_{i+1}². Correct |
| t, u and U | Jacobian and powers of t correct. U is a normal-crossings distribution after blow-up; pull-backs of smooth functions stay smooth, so the order is finite and does not depend on z |
| rotation | φ ≠ 0 for \|arg x\| < π/2, and the sector is simply connected, so φ^α is fixed. Both exponents ±α have power bounds. θ from line 101 exists up to \|arg z\| = π − ε. The tree is meromorphic in (S, α), so continuing in α at fixed rotated contour and continuing in arg z agree |
| derivatives | each brings t S_r = O(τ\|z\|) or a power of 1 + τ. Bound correct for Λ > 0 |
| z → 0 | same with D_r. Reflection i ↔ i+1 maps the partial sums onto themselves (total zero), so the conditions agree |
| step 2 | Correct also with several variables: every factor with a small variable is analytic there, every other factor is a fixed distribution in the variables near 1. Cauchy's estimate gives the (4/3)^k. Radii that avoid all discs exist for small discs, and the maximum principle fills them, since H is holomorphic |
| step 3 corner | measure and exponents give τ_1^{Λ−1} η^{Λ₁−1} exactly. The last integral gives min(Λ, Λ₁). Correct |
| leg 1 between two b's | Correct |

## Numbers

`six.py` (13 s), six points, sums of Beta functions with 80 digits. This is new relative to `falloff.py` (five points).

| test | fitted powers (z from 1000 to 8000) | predicted |
|---|---|---|
| A, odd exponents, arg z = 0, 90, 150, 170, 177 | 9.33 to 9.37 | 9.35 |
| A, continued, α = −2.4 and −1.7 | 8.48 to 8.52 | 8.5 |
| A, continued, α = −5.35 | 5.72 to 5.78 | 5.75 |
| A, z → 0, 0 and 170 degrees | within 0.1 | same |
| B, leg 1 next to the pair, S₁ = 0.37 and −2.63, up to 175 degrees | 4.04 to 4.06 | min(8.35, 4.05) |
| D, leg 1 between i and i+1, 0, 90, 170 degrees | 3.595 to 3.605 | Λ₁ = 3.6 |
| D, string relation against the direct integral | 1e-80 | 0 |
| C, order between the poles | log\|I\|/\|z\| stays bounded | bounded |

In D the exponent between leg 1 and b_1 is an integer. Then the integral over leg 1 decouples from z, and the power is automatic. D checks the phases of the relation, not the falloff for general exponents.

In B with Λ < Λ₁ the fit gives Λ₁, faster than the bound. The integrals there have integer exponents for leg 1, and the coefficient of \|z\|^{−Λ} vanishes. So this case is no test of the Λ term. `falloff.py`, rerun, has a five-point case where it is seen (2.67 to 2.71 against 2.70).

## Theorem AD

- *Step 0.* Correct with finding 8. The exchanged levels that can differ are those of X and X' only, so at most two poles. X4 makes D₁₂ rational. At the zeros of sin π(a+b) the factor sin πa is ±sin πb ≠ 0, so D₂₁ would have infinitely many poles, against at most two. The nondegeneracy step is correct: it uses couplings of Y to *other* levels only, and these are known. X = gluon is also covered by the general argument. The sign rule at m = 0 gives the other edge. The threshold in b depends on X, X'; continuation in b removes it.
- *Tool.* Correct. ε is chosen after the order. Both ends are used.
- *Step 1.* Correct with finding 2. *Step 2.* Correct with finding 3.
- *Corollary and table.* Correct with finding 6. The graviton bound does not use R.
- Lemma L serves the difference on the common set above the larger threshold, as the text says.

## Theorem AC

Signs of step 3 redone: with s_x = sin πx, s_{a+b} = e^{iπb}s_a + e^{−iπa}s_b, and the relative signs for integer δ are right. Table of step 4 and its version for the other edge: all channels are there, with the right factors, and the induction on the smallest distance closes. In step 1, "for the other order" refers to the other edge; the other cyclic order is covered by exchanging X_1 and X_2. Step 5 correct. The proof does not use the string's trees.

## Earlier findings

| finding | state |
|---|---|
| 111-1 direct proof as main theorem | done (AD) |
| 111-2, 112-4 framing | done in LIFT.md; headline lacks X4 (finding 6) |
| 111-3, 112-3 common set, weaker R, string proof | done, but the sign conditions are misstated (finding 1) |
| 111-4 powers next to the pair | done, proved |
| 111-5, 112-6 one leg outside 𝒯 | done |
| 111-6 (P) | dropped with (G), fine |
| 111-7 two times, polarisations | done |
| 111-8 numerics | done; the docstring now names LIFT.md |
| 112-1 equal masses | done here and in FORCE.md |
| 112-2 X4 near b = 0 | done under Setting, not in the headline |
| 112-5 table | done except the ten filled dimensions |
| 112-7 R₁ only for AC | done |
| 112-8 induction carries all statements | step 1 with a wrong reason (finding 2), step 2 silent (finding 3) |

## Is Lemma L standard?

Largely. Large-z behaviour of string trees under shifts of two neighbours is in 1002.5029 (Boels, Marmiroli, Obers) and 1002.4674 (Cheung, O'Connell, Wecht, with the pomeron operator). Continuation of these integrals by resolution of singularities is in 1905.10879 (Bocardo-Gaspar, Veys, Zúñiga-Galindo). Checked: titles and summaries of the arXiv abstracts, not the papers in full. I do not know a source for the exact form used here (uniform in |arg z| ≤ π − ε, all tower legs, finite order, a third leg at rest). LIFT.md should cite these beside the lemma.

## Not checked

Theorems V and F beyond the steps used. Irreducibility of the momentum varieties. Massive spinning legs numerically. The Λ term for the slot next to the pair at n = 6. The slot between i and i+1 with general exponents. The logarithm at Λ = Λ₁. C and X4 for the string's trees with general states. Line 136 (reduction to finitely many states) only for plausibility.

Finding 1 was split, finding 8 added and one wrong remark in finding 5 removed after a second internal reading of this report.

## Rating

Overall **5.5/10**. The string half is now proved, which removes the largest hole. The input is unchanged and still contains C for the whole tower.
Novelty **4/10** for the chain with AD, 3 for AC, 2 to 3 for Lemma L.
