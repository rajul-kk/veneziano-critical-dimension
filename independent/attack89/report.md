# Attack on Theorems PP and QQ (`tendim/RANK.md`)

Check: `python -B -X utf8 check.py` (under a minute). **(C)** computed, **(A)** argued, **(Q)** quoted.

**Result.** Parts 1 and 2 of PP survive. The assumption of non-negative mixing is not needed: a third component of the same equation fixes the mixing to zero, and r = 16 − s_i/n. But the averaged equation is exactly the Green-Schwarz factorisation of the ten-dimensional gauge anomaly, which must be said. QQ is correct for small δ but nearly assumes its conclusion.

## 1. Verdicts

| Item | Verdict |
|---|---|
| 1. 30 and 12 independent of k | survive (C, two ways) |
| 1. Root p = −1 | survives, better reason available (A) |
| 2. KK components vanish | survives, derivable (C) |
| 3. Weights, counting, quotients | survive (A) |
| 3. Heterotic agreement as a test | **not independent** (C) |
| 4. r ≤ 16 | correct but weak, **repairable** (C) |
| 4. "No anomalies" | **misleading**, repairable (C) |
| 4. r + k = 26 − d | survives (A) |
| 5. Orientifolds | arithmetic survives; **"every allowed number" wrong** (C, Q) |
| 6. QQ, small δ | survives (C, A) |
| 6. QQ, finite δ | **fails on the leaf**, repairable (A) |

## 2. The equation in one line

Let F(x) = F_abcd x_a x_b x_c x_d and x² = Σ x_i². With p = −1 and no KK components, for k = 1 to 6 (C),

**L_i F = ∂_i²(x² F).**

So 30 = 6·5 and 12 contain no k. Averaged, with charges of uniform density,

**x² F ∝ Σ_Q (Q·x)⁶.**

This is X₄X₈, the gauge part of the 10d anomaly. Part 2 is a ratio of two of its coefficients. That anomaly cancellation fixes these F⁴ terms is known ([hep-th/9707126](https://arxiv.org/abs/hep-th/9707126), search extract, Q).

*Lattice integral at fixed radii, second derivative in A (C):*

| | R = 4 | R = 8 |
|---|---|---|
| Δa/κ²a, SO(32), k = 1 | 30.72 | 30.18 |
| Δa/κ²a, SO(32), k = 2 | 30.80 | 30.20 |
| ΔF_iijj/κ²(a/4 + 12F_iijj), same E8, k = 1 | 1.013 | 1.003 |

Errors fall as 1/R². For different E8 factors the two terms cancel, which tests 12 against 1/4. So the signs are right and the omitted first-order terms are subleading.

**Radius exponent.** For general p the own coefficient is 30 − k(p + 1). The averaged equation then requires a ∝ 1/V, so p = −1. For p = 2 − k the coefficient k² − 3k + 30 is never zero, so that root is excluded for a charged sheet, without strings or NN. This covers k = 1 and k = 3 too.

**KK components.** Solved as unknowns (isotropic, even in m) with p = −1, they all vanish (C). At A = 1/2 on a circle F_iimm/F_iiii = 3·10⁻⁴, 2·10⁻⁵, 1·10⁻⁶ for R = 4, 8, 16. Non-zero ones would change 30: a tree term gives 25 for k = 1, so c must be removed first.

## 3. Part 3

**The assumption is unnecessary.** Move i and look at F_jjll. If no state is charged under three sheets,

F̄_iijj + F̄_iill + F̄_jjll = 0 for every triple.

For r ≥ 5 every average then vanishes (C, r = 5 to 8), all n_ij = N_i/15, and

**r = 16 − s_i/n, with no condition on the sign.**

This needs every sheet to move on such a torus, and one to be charged. For r ≤ 4 the bound is trivial.

SO(30) shows the difference: F̄_iijj/a = +1/672, so PP allows it, but the triple equation excludes it (C).

**States charged under many sheets.** With uniform densities, x² must divide Σ(Q·x)⁶. Among simply laced root systems this leaves A1, A1+A1, E8, E8+E8 and D16 (C for simple factors of rank below 20, A for sums). So r ≤ 16 holds there too.

**Circularity.**
- The 16 is not put in by hand; it comes from 30 = 2(r − 1).
- But a small T^k with k KK partners is the decompactification limit to ten dimensions, where the answer is the 1984 Green-Schwarz result. The gain is that only supersymmetry in d dimensions is used, without chirality.
- The KK partners are a strong assumption. The low-energy spectrum shows neutral vectors, not that 𝓜 is a torus.
- "Non-negative" refers to F − c/3, not to the measured coefficient. The repaired formula contains only charges.
- If N_i = 0, part 2 is 0/0: U(1)^496 obeys all equations with F = 0. Add "a charged sheet".

**Counterexamples.** No consistent theory with r > 16 was found. The CHL string (one E8) is compatible (A). ℤ_n triples were not tested.

## 4. Counting and orientifolds

- A state Q is massless at |Q|^k points of the cover, so its total weight is Q⁶. For T^k/ℤ₂ the cover multiplies n and N alike.
- O⁺: one image state, weight 2^{6−k}. Changing O⁻ to O⁺ costs 2·2^{5−k} in the tadpole, the same number. That match is the content; the loop in `rank.py` then checks an identity. Half branes, Õ⁻ and Õ⁺ are counted correctly.
- One O⁺ on T³/ℤ₂ passes the loop with rank 15, but the 7d ranks listed in 1912.06144 are 19, 11, 7, 5, 3, 1 (Q). *Repair:* "every number that satisfies the tadpole condition".

## 5. Theorem QQ

- *Correct:* the radius (0.1398 against 0.1414 for k = 2, δ = 0.1), averaging over immersed balls, overlaps with the neighbourhoods, d = 5 to 9.
- *Two spaces.* λ = 30 − 5k belongs to the leaf H^k, which is infinite, so there the hypothesis can never hold. *Repair:* state QQ for flat 𝓜 at leading order in δ.
- *Plausibility.* The equation says that a changes by order one within a Planck distance. Denying this over an unlimited region contradicts it directly. In the non-compact alternative a simply varies.
- *Tree term.* The condition must hold for a − 8c. A nearly constant measured a, as at weak heterotic coupling, does not imply it. For type I sheets the motivation is fair.
- "Finitely many points" excludes periodic arrangements by assumption.

## 6. Novelty

- 1912.06144 (read, Q) assumes completeness, a strong distance conjecture, supersymmetry and unitarity on the string, and uses anomaly inflow. PP uses none of these.
- No derivation of the rank bound or of tadpole cancellation from the F⁴ equation was found in a few short searches.

## 7. Ratings

| | As written | Repaired |
|---|---|---|
| PP | 4.5 | 5.5 |
| QQ | 3 | 3.5 |
| NN + OO + PP + QQ | 5.5 | 5.5 |

PP stays below 6 because its limit is the ten-dimensional one, where the result is known.

*To raise it (6 to 6.5):* derive the torus and its KK partners from G1 to G4; or treat non-uniform densities and obtain the reduced ranks (9 and 1 in 9d, 10 and 2 in 8d), an open question in 1912.06144.
