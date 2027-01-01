# Attack on Theorem YY (`tendim/NINERANK.md`)

Check: `python -B -X utf8 check.py` (40 s, one core, exact). **(C)** computed, **(A)** argued by hand, **(Q)** read in the source. `review79` was not read.

**Result.** The proof as written does not hold. Part 2 has two real gaps: the lattice L ⊕ U² in d = 7 is assumed and is wrong for a known theory, and the factor 5 is not proved at the cusps where it is used. Both disappear with one change (section 3): use the circles only to get "W charges are a union of classes modulo M", and do the modulo 5 argument in d = 9. I found no gap in the repaired proof. The statement survives under slightly weaker assumptions (d = 8 is enough). No counterexample was found.

## 1. Verdicts

| Item | Verdict |
|---|---|
| (a) K = E8 ⊕ ⟨t⟩ | holds; r can also have norm 8 or ½ (finding 3) |
| (b) genus of pairs, a = 1, t' = t | holds; one case not written (finding 6) |
| (c) complements w^⊥ | criterion false, conclusion true (finding 4) |
| (d) reduction to ab | holds |
| (e) 15 D_E = 8 D_A, d = 7 cusps | **gaps**: findings 1, 2, 3, 5 |
| (f) congruence property | holds; one wording point |
| (g) modulo 5 | holds if L'/5 is non-degenerate, which is not shown (findings 1, 6) |
| (h) reflection groups | holds, confirmed by computation |
| (i) lifting, Goursat | holds |
| (j) the shift | holds |
| (k) physics | an extra assumption, not circular |
| (l) novelty | the result is known, the route is new; citations are fair |
| **Statement of YY** | **survives, with the repair of section 3** |

## 2. Findings, most severe first

**1. L' = L ⊕ U² is not justified, and it fails for the CHL string (Q, C).** Part 2, step 2 puts the theory on two circles and takes L' = L ⊕ U².
- Supersymmetry gives only: the null vector ℓ of a circle has ℓ^⊥/ℓ = L. How ℓ pairs with the winding charges depends on the smallest string charge. It can be U(κ), with κ not 1.
- For CHL, L = II_{9,1} in d = 9, but the lattice in d = 8 is U ⊕ U(2) ⊕ E8 (hep-th/9806030, 2104.07131), of determinant 4. L ⊕ U would be unimodular. So the step is false for a theory that the theorem itself lists.
- If 5 divides κ, L'/5 is degenerate and step 3 has no start.
- *Repair:* section 3. It holds for every L'.

**2. At a general null 3-space the factor 5 can be lost (A, C).** The shifts of A1 are only a union of a classes of G/2G, because A1 has no second root to close them. The equation is then 15/n_E = 8a/(2^k n_A), with n_E, n_A the indices.
- For k = 1 only a = 2 is possible, and n_E = 15 n_A/8. Good.
- For k = 3, a = 4 to 8 are possible. For a = 5 one gets n_E = 3 n_A, without the factor 5.
- Step 6 chooses a general null 3-space, so it does not contradict step 1. For Λ containing both circle vectors a is 8 and all is well.
- *Repair:* use only cusps of the d = 9 theory. Section 3.

**3. "Now r has norm 2" is not proved, and "divisible by 15" can be false (A, C).** Integrality allows the generator g and 2g as roots. So for t = 2 there may be W charges of norm 2, of norm 8, or both; for t = ½ of norm ½, of norm 2, or both.
- One length: 15/n_E = c/n_A with c = 8, 512 or ⅛. Then 15 divides n_E.
- Both lengths, k = 1: let g carry shifts of index n. The reflections and the rule "no root together with its double" leave one case, 15/n_E = 33/(8n), or 64 times this. So 5 divides n_E, but 3 need not.
- That rule is essential. Without it 65/8 is possible, and 65 = 5·13 loses the 5.
- *Repair:* replace 15 by 5 and add these lines.

**4. The criterion in Part 1, step 3 is false (A, C).** "w^⊥ is E8 ⊕ ⟨2m⟩ only if some null vector pairs to ±1 with w" fails for w = 2e + 3f. Then w^⊥ = E8 ⊕ ⟨12⟩, but the least pairing is 2. The same happens for every m = ab with coprime a, b > 1. So the proof does not cover m = 6, 10, 12, …
- *Repair (shorter than the original):* count roots. For v = αe + βf + x in w^⊥ with v² = 2 one gets |x − αy/2|² + α²m/2 = 2. So w^⊥ has 144 roots for m = 2 (D9), 132 for m = 3 (E7 + A2), and 128 or 112 for m ≥ 4. E8 ⊕ ⟨2m⟩ has at least 240. No criterion on null vectors is needed.
- m = 2 and m = 3 are therefore safe. The roots of D8 or E7 in w^⊥ pair to 1 with another root.

**5. In d = 7 a third root system passes TT (A, C).** For rank 9 and k = 3, 2N + s + 8p = 32 has the solution p = 1, s = 6, that is BC9. The text says that every cusp has E8 + A1, but WW shows this only for k = 1.
- For L' = L ⊕ U² it is still true: with t = 2 every K' is even of determinant 2, so K' = E8 ⊕ A1 (one class), and its only reflections are those of E8 and A1. For t = ½ take duals. For other L' it is open.
- *Repair:* say this, or avoid it by section 3.

**6. Steps that are used but not stated (A).** Each is true.
- *L/5 is non-degenerate.* As in XX, step 5: L = E8 ⊕ P. Another cusp has the quotient H³ ⊕ P_5 at 5 and K at the other primes. By WW and Part 1 it is E8 ⊕ ⟨t⟩ again, so P_5 is unimodular.
- *Q cannot move to the rank 1 part.* At the prime 2, (Q,K) is everything and Q/2 is not in K. For q = g of norm 2, (q,K') is even. For q = 2g, q/2 is in K'. So the pairs are not in one genus.
- *"E8 type" is not a property of the charge alone.* For t = 2, a W charge g + n with n primitive is equivalent under O(L') to a root of E8, so it can be of E8 type at another cusp. Use all W charges of norm 2 instead. Nothing else changes.
- *Classes modulo M* means: among vectors of norm 2. This needs strong approximation for the spin group of Q^⊥, not only Kneser's theorem.
- *Norms.* All possible norms ½, 2, 8 are units modulo 5.

**7. The assumption on circles is a new one (A).** Finite volume in d = 7 does not follow from finite volume in d = 9. The known symmetries of the reduced theory (Γ, shifts, changes of the circle basis) all preserve the null space of the circles and generate a group of infinite covolume. So the assumption contains a T-duality of the circles.
- It is not circular: it says nothing on N_V or on L. It is as plausible as B1.
- But WW and XX do not need it. The text should say that YY assumes more than they do. One circle is enough (section 3).
- It enters only through the congruence property. In d = 9 the real rank is 1, and Γ of finite index need not be a congruence group. This is the exact reason why a circle is needed.

## 3. The repaired Part 2

Assume B1 and B2 also for the theory on one circle (d = 8), with any lattice L' in which the circle vector ℓ has ℓ^⊥/ℓ = L. Steps 1 to 5 below replace Part 2.

1. *Indices.* By findings 2 and 3, at every cusp of the d = 9 theory orthogonal to a W charge of E8, 5 divides n_E.
2. *Classes.* L' has signature (11,2), so Γ' contains a congruence subgroup. The W charges of norm 2 in L' are a union of classes modulo some M. Write ℓ^⊥ = L ⊕ ℤℓ. The W charges in ℓ^⊥ are Q + nℓ, with Q a W charge in d = 9 (WW, step 1). So the W charges of norm 2 **in L** are a union of classes modulo M. L' is not used again.
3. *Modulo 5, inside L (rank 11).* Define V, r_0, n_1 as in YY, with W charges in L. All cusps orthogonal to Q have E8 + A1 by WW. So n_1 ≥ 8. As V̄ ∩ ⟨Q, Q_2⟩^⊥ has dimension at least 6, it contains a null line. It comes from a cusp, so 8 ≤ n_1 − 2. From n_1 + 2r_0 ≤ 11: n_1 = 10 or 11 and r_0 = 0.
4. *The group.* Steps 4 and 5 of YY hold for n = 10 and 11 without change.
5. *Contradiction.* Take a null line in 𝓥 orthogonal to Q, with generator v, and s = Q/2. The shift s∧v takes Q to Q + v. For an integral primitive null λ close to it at 5 and orthogonal to Q, Q + M'λ is congruent modulo M to an image of Q, where M' is the part of M prime to 5. So it is a W charge, n_E divides M', and 5 does not divide n_E. This contradicts step 1. ∎

This also removes the need for null 3-spaces, for BC9 and for U². It shows that d = 8 suffices in place of d = 7 (the F⁴ equation is still taken from d = 7, as in WW).

## 4. Attack points that failed

- *The group modulo 5 (C).* W(E8) has 14 orbits on the non-zero vectors of E8/5. Adding one more root, in all 11 non-degenerate cases of dimension 9 the orbit is every vector of norm 2. The same holds in 6 random cases in dimension 10 (three with a degenerate 9-space inside) and one in dimension 11. So the group contains Ω. This supports the classification independently; I did not get the original text of Wagner or of Zalesskii and Serezhkin.
- *Symmetric and monomial groups.* The simple quotient O8⁺(2) of W(E8) does not act on 15 or fewer points, so these contain no W(E8) at all.
- *Choice of the R_i.* If a root R of the component is outside the span U so far, some such R is joined to a root in U, so it is not orthogonal to U and is joined to a chosen basis root. A connected basis on a non-degenerate space gives an irreducible group.
- *Radical and dimensions.* rank(V ∩ Λ^⊥) is at most n_1 − 4, then n_1 − 6, as claimed. Null spaces modulo 5 lift, since ⟨Q, Q_2⟩ has determinant 3, a unit.
- *Lifting to ℤ₅.* For h ≡ 1 + X modulo 5 with X² = 0, h⁵ ≡ 1 + 5X modulo 25. The Lie algebra is irreducible modulo 5, so the whole kernel of reduction follows.
- *Goursat.* A Sylow 5-subgroup in GL_n(𝔽_p), p ≠ 5, n ≤ 15, has derived length at most 2; that of Ω_n(5), n ≥ 10, has at least 3. The primes 2 and 3 and a non-unimodular L_2 do no harm, because only sections of GL_n matter.
- *Spin versus O.* The shift s∧v is unipotent, so its spinor norm is trivial.
- *Odd ab, canonical sublattices.* If M' = h_pM_p, define K' by h_pK_p. Then K' has the canonical sublattice M'. So another class of M gives another class of K, with q kept. t = 1 gives ⟨4⟩, that is m = 2.
- *Known theories.* None in d = 9 has N_V = 10.

## 5. Novelty

- 2303.13585 (Q): "our work fixes the charge lattice for all 9d theories, regardless of the rank". It takes the ranks from earlier work and uses distance, cobordism and black hole arguments. That the lattice is even and self-dual is taken over from string theory.
- 2008.11729 (Q): rank 1 modulo 8 from cobordism, parity and anomalies; section 5 asks for "an underlying reason for self-duality".
- YY quotes both correctly. "No anomaly is used" is right. In exchange it assumes finite volume, also on a circle, and B3. It says nothing for N_V ≤ 4, where 2008.11729 leaves only 1.
- Short searches found no other derivation of this kind.

## 6. Ratings

| | Rating |
|---|---|
| YY as written | 3 (two gaps) |
| YY repaired | 5 |
| NN + OO + PP + RR + SS + SS′ + TT + WW + XX + YY, repaired | 6 |

The d = 9 statement is now complete above the threshold, by a route that uses no anomaly. The mathematics is standard, the result is known in the field, and everything rests on finite volume, now also after reduction. That keeps it below 7.
