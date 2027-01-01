# Attack on Theorems VV and WW (`tendim/RANKS.md`)

Check: `python -B -X utf8 check.py` (35 s, one core). **(C)** computed exactly, **(A)** argued by hand, **(Q)** read in the source. `attack93` was read after the main steps had been rederived.

**Result.** I could not break either theorem. VV is correct, but it is already stated in the paper that RANKS.md cites. WW is correct under its assumptions, including the strong-approximation step. The text needs repairs at five places. One of them is a forgotten case, which does not change the list of ranks.

## 1. Verdicts

| Item | Verdict |
|---|---|
| VV, statement | survives (A, C); the range of circles is misprinted |
| VV, novelty | none: it is in 1702.01926 (Q) |
| WW step 1 (B2) | survives for all sets of shifts (A, C) |
| WW step 2 (lattices K) | survives (A) |
| WW step 3 (second cusp) | survives, also for lattices that do not split (A, C) |
| WW step 4 (contradiction) | survives; K = D12* is not mentioned |
| WW, table | correct above the threshold; "known: 1" in d = 9 lies outside B1 |
| Known counterexample | none found |
| Circular? | no |

## 2. Findings, most severe first

**1. VV is known, in the cited paper (Q).** 1702.01926, appendix on the "Ward identity in the degeneration limit O(p,q) → O(p−1,q−1)", solves the equation for zero charge. The result is F = R·F^{(p−1,q−1)} + 3c₀R^{q−6}δδ, for "a solution F^{(p−1,q−1)}" of the same equations on G_{p−1,q−1}. That is VV. Its section on decompactification gives the same formula for the string integral.
- The paper also fixes the coefficients (2−q)/4, 4−q, 3 for every q by integrability. Only the *form* of the equation needs supersymmetry.
- *Repair:* quote it. Change "No statement of VV was found". The only new part is the remark that a theory in d = 8 or 9 can be put on circles to use this.
- *Gain:* the paper has two power solutions, R and R^{q−6}. So the factor 1/r need not be assumed. The second one is a constant δδ term, smaller by R^{q−7}. It is the loop of massless fields, which RANKS.md does not mention. It drops out as R → ∞.

**2. VV is not needed for WW (A, C).** Put the theory from d = 9 or 8 on circles down to d' = 7 and use SS′ and TT there, at the null space Λ ⊕ ℤℓ.
- The W charges in (Λ ⊕ ℤℓ)^⊥ are Q + nℓ with all n. So Λ_B, P and T each gain ℤℓ. Then s stays and p doubles, and s + 2^{6−k}p does not change. The indices for F4 and G2, and B2, do not change either.
- The shifts along ℓ are large gauge transformations. The others come from B1 in d dimensions.
- This is shorter. It uses only the averaged equation in d' = 7, never the local one in d = 8 or 9. *Repair:* use it as the main proof, and VV as a remark.

**3. A case is missing in step 4 (A, C).** N = 12 leaves two lattices, K = D12 *and* K = D12*. ℤ¹² is excluded, because ℤ⁴ has B4 only.
- D12* goes with p = 0 and s = 8, so k ≥ 3. At the second cusp it gives E8 + D4*, which has F4 with the right density 1/8. The constants c of E8 and F4 agree. So this is a second phantom at N_V = 15, d = 7. RANKS.md names only U³ + D12, and `attack93` says wrongly that its finding 4 removes s = 8.
- *It can be removed by a third cusp.* Its simplest lattice is U³ + D12*(2). This is 2-elementary, even, with discriminant 2¹⁰ and integral norms on the dual. By Nikulin it equals U(2)³ + D4 + D8. All norm-2 vectors with (Q,L) = ℤ are one orbit (Eichler, since L contains U²). So a W charge is orthogonal to a null space with quotient D4 + D8. There the D8 part is of type C8, which Lemma 3 with Lemma 2 forbids. I did this only for this lattice, not for other L with K = D12*.
- U³ + D12 is not removed this way: its discriminant, 2², is too small for a cusp of another genus.
- *Repair:* name both lattices. "12 needs d ≤ 7" stays true.

**4. In d = 9 the known theories with N_V = 1 violate B1 (A).** SO(1,1) is a line. For the known charge lattices, which contain null vectors, the integral automorphism group is finite, so the volume is infinite. Some of these theories may have no W boson either. The table shows "1" as if the theorem covered it.
- *Repair:* say that B1 is assumed for N_V + k ≥ 3, or that nothing is claimed below N_V = k + 4.

**5. The threshold.** WW derives nothing below N_V = k + 4. So "derives 9, 17 and 10, 18" is right only with "or N_V ≤ k + 3". Montero and Vafa exclude 3 and 4 too. In this respect WW is weaker.

**6. The number of circles in VV.** "8 − k or fewer" circles would reach d = 2. Correct: from 3 − k to 6 − k circles, so that 4 ≤ d' ≤ 7.

**7. How firm is d ≤ 7? (Q)** 1702.01926 does the linearised superspace argument in d = 3. For 4 ≤ d ≤ 7 it says that the general tensor "would arise" from similar superfields. The gravitino terms are not computed, and in d = 4 a source is added. "Known from superspace" should be "argued". 1608.01660 states the equation for d = 3. It is no independent support for higher d.

**8. The script `ranks.py`.**
- VV: it tests one contribution with a random tensor. "The other powers of r tested fail" is not evidence against other powers; finding 1 is.
- WW: it uses the null vector (3,−3; z), so the lattices differ at the prime 3. The proof changes the prime 2. Both are valid, but the text should say so. D_m, D_m*, N ≥ 11 and the W charge are not tested. `check.py` does this.

## 3. The crucial step 3, rederived

Let h be the 2-adic rotation, extended to act trivially on Λ and its partner. It needs only the *rational* splitting. Let g be a rational element of Spin(Q^⊥), close to h at 2, with gL_p = L_p elsewhere.
- (gΛ)^⊥∩L / gΛ∩L is, by g⁻¹, the quotient of g⁻¹L at Λ. This equals K at p ≠ 2 and h⁻¹K at 2, because h preserves Λ and Λ^⊥. So glue between Λ and K plays no role. The text should give this line.
- *gL = L* is neither claimed nor needed. gΛ is just another null space in L ⊗ ℚ.
- *Finite index of Γ* does not matter. SS′ applies to every null space of rank k orthogonal to a W charge.
- *Q is still a W charge*: gQ = Q, and Q is massless on its whole locus Q_R = 0, which is connected.
- *Spinor norm:* reflections of ℤ₂⁹ in vectors of norm 1, 3, 5, 7 and 2 give all classes of ℚ₂*/squares. The even sublattice and its dual follow ℤ^N, since h keeps norms.
- *Strong approximation* needs rank at least 3 and non-compactness at infinity: true, the signature is (N_V − 1, k).
- *N ≥ 11* is needed so that h fixes e_1 and e_2. For N = 9 and 10 the second cusp exists too, but Q can lie in E8. There E8 + A1 and E8 + B2 are not excluded for general k.

*Explicit tests (C):* K = ℤ^N, D_N, D_N* for N = 9, 10, 11, 12, 15, 16 with the null vector (3,−3; 0, 1⁶, −2³). For N = 11, 12, 15 also non-split lattices: (v,L) = 2ℤ, charges x + ½(x,e_1)v, null vector (48,−3; 0, 4z). Every case gives E8 + (ℤ^m, D_m, D_m*), from counts of vectors of norm 1 and 2.

## 4. Attack points that failed

- *VV, tensor identity.* For a single charge the function ∫dt t^{k/2−2}P_abcd(Q_L,t)e^{−tQ_R²/2} obeys the full equation for k = 1 to 6, all k old directions included, up to a t-derivative (C). It fails with the coefficients of k + 1. Summing over the shifts of a circle takes k + 1 to k, and the components mm.. and mmmm vanish exactly.
- *VV, frame and dilaton.* In the string frame the one-loop term is R times the old one, and e^{−2φ'} = R e^{−2φ}. So "tree plus dilaton-independent" goes over to d = 8, 9 by itself. In Einstein frame it means fixed powers of the dilaton. This is an assumption and is stated. Several circles in sequence are harmless.
- *VV, circular with step 3 of SS′?* No. That step uses the same decoupling, but only for the average and at a cusp.
- *Step 1.* The shifts contain 0, generate G and are invariant under 2G. With 3 classes the only period is 2G, so s, p ≤ 1. A/B = 8 never occurs (C).
- *Step 2, finer lattice.* The spin argument holds for every charge, and L is by B2 the lattice of all charges. For odd N the group D_N*/D_N is ℤ₄, so only three lattices exist. D8⁺ = E8 has p = s = 0 and would need N = 16. D12⁺ likewise.
- *Step 4, mixed reflections.* A reflective v = c(a,b) with a ∈ E8, b ∈ M* needs c(a² + b²) ≤ 2, so a = 0 or b = 0 (A). ℤ^m and D_m have the m² reflections of B_m, except D4 with 24 (C). D3 is A3 but has the reflections of B3. Spinors of D8* have norm 2 but are not reflections.
- *Subsystems.* Two factors, each of full rank, and at most two components: so one irreducible system each. In E8 only E8 passes; D8 and A8 fail (C), and A1⁸ has too many components. B3 to B8 contain nothing that passes.
- *Known theories.* N_V − k is 16, 8, and at most 4 for the others: d = 7 has 19, 11, 7, 5, 3, and ℤ_n cases in d = 4 to 6 follow the same pattern (from memory, partly Q). No theory with N_V − k = 11, 13, 14 or 15 is known to me. Islands have N_V < k.

## 5. Strength and novelty

- Everything rests on B1. Finite volume and Γ of finite index give a ten-dimensional limit at *every* cusp, and WW uses this more than SS′ does.
- Against Montero and Vafa (2008.11729): they assume cobordism, exact parity and anomalies, and also remove 3 and 4. WW assumes finite volume, the F⁴ equation, a charge lattice and one W boson, and still quotes parity to remove 10 (d = 9) and 9, 11 (d = 8). It is a different route to known numbers. "N_V − k ≤ 10, 12 or 16" for d = 4 to 6 seems new, but no known question needs it.
- 2306.07766 (d = 8) works with reflective lattices and anomalies. It keeps extra lattices for l = 18 and l = 10, among them D4 + D4 and D8*. The second-cusp method could be tested on these. This would be a real advance over that paper.
- Two short searches found no use of a second cusp of the same lattice for this purpose. For mathematicians, comparing root systems at all cusps is standard (reflective lattices, Niemeier-type arguments).

*To raise it:* use all cusps, also those of another genus (finding 3), and classify the lattices L, not only the ranks. Remove N = 9 for k = 1 without parity. Decide U³ + D12. Go below the threshold.

## 6. Ratings

| | Rating |
|---|---|
| VV alone | 1.5 (correct, already known) |
| WW alone | 5 |
| NN + OO + PP + RR + SS + SS′ + TT + UU + VV + WW | 5.5 |

WW makes the chain cleaner, but the result is conditional on B1 and the numbers are known. A classification of the lattices from the same input could reach 6 to 6.5.
