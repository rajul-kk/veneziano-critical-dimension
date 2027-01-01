# Second attack on Theorem YY (`tendim/NINERANK.md`, repaired version)

Check: `python -B -X utf8 check.py` (about 40 s, one core, exact). **(C)** computed, **(A)** by hand, **(Q)** read in a source or search summary. The verdict was reached before attack96 was read.

**Verdict: the proof holds.** I found no fatal or serious gap. Four steps are stated too briefly or claim slightly too much (findings 1 to 4); all four are closed below. The same argument seems to exclude N_V = 11 in d = 8 without any circle assumption (section 2). That would make the circle assumption of YY weaker and more natural.

## 1. Findings, most severe first

**1. Part 2, step 4: the support for the classification is overstated (medium, closed).** The text says attack96 confirms the group by computation in dimensions 9, 10 and 11. Attack96 covers dimension 9 fully, but only 6 random cases in dimension 10 and one in 11. The quoted classification was not read, so dimensions 10 and 11 rest on it alone.
- *Repair, without the classification.* Let S be the set of norm 2 vectors reached from the R_i by the group.
- *Dimension 9 (C).* W(E8) has 14 orbits on the non-zero vectors u of U = E8/5. In all 11 cases R = u + w with w² ≠ 0, S is every vector of norm 2.
- *One dimension more (A).* Let X be non-degenerate of dimension at least 9 with Ω(X) in the group, and R = a + w with a in X, w orthogonal to X, a and w² not 0. Ω(X) is transitive on the non-zero vectors of one norm. So S contains all a' + w with a'² = a². The reflection of R in a' + w has w-part 1 − (a,a') − w². As (a,a') takes every value, all layers are reached, so the group contains Ω of X + R.
- *Null w (A).* If w² = 0, the w-parts span the non-degenerate complement, so some R' in S has a w-part w' with (w,w') ≠ 0. A reflection of one in the other, after moving R by W(E8) or Ω(X), gives a root with w-part of non-zero norm and non-zero part in U or X. If R' has no part in U or X, first reflect R in R'; this gives a suitable null partner. Then go on as before.

**2. Part 2, step 2: "signature (11,2), so Γ' contains a congruence subgroup" needs its reason (small, closed).**
- It is the congruence subgroup property of the spin group (Kneser; Witt index 2). The searches confirm this result, but I did not read the original (Q).
- The "classes modulo M" statement then holds (A). For p not dividing 2·5·det L', the spin group of L'_p is transitive on vectors of norm 2. For the other primes the orbits of a small open subgroup are open and the set of norm 2 vectors is compact, so finitely many orbits occur and one M works. Strong approximation for Q^⊥, signature (10,2), makes the local isometry global. Several orbits do no harm.
- L versus L' does no harm. ℓ is primitive, and R ≡ Q modulo ML lifts to R ≡ Q modulo ML'.

**3. The circle assumption has a second part that the theorem does not state (small).** Step 2 also uses that a W charge without winding in d = 8 is a W charge in d = 9 plus nℓ. This is true for a plain circle: such a state is a momentum mode of a d = 9 field, and its BPS mass can vanish only if the d = 9 mass does. With a twist it is false, but then ℓ^⊥/ℓ is not L either.
- *Repair:* say "a circle without twist", or use section 2, which needs neither ℓ nor this statement.

**4. Small omissions (A).** All are true.
- Step 3: K' at the new cusp is first E8(a) ⊕ ⟨t'⟩. That a = 1 and t' is 2 or ½ needs Part 1, steps 2 to 4, at that cusp. The prime 2 is unchanged, so Part 1 applies.
- Step 5: M must be taken divisible by 5. "Not a section of O(L_p)" has a short proof. A 5-subgroup of GL_11(𝔽_p), p ≠ 5, has an abelian normal subgroup of index at most 25. The Sylow 5-subgroup of Ω_10(5) or Ω_11(5) has order 5²⁰ or 5²⁵, and its abelian subgroups have order at most 5¹⁰ or 5¹¹ (quoted). This covers p = 2, 3 and non-unimodular L_p.
- Step 1: "with the reflections this leaves one case" deserves its two lines. With T = aℤ over g, the reflections give P ⊂ aℤ and P + 4a = P for the set P over 2g. As P has no even multiple of a, P is the odd multiples of a.

## 2. A stronger statement: N_V = 11 in d = 8 (A, C; new, not attacked)

*Under the assumptions of WW in d = 8, N_V = 11 is excluded.* Here L itself has signature (11,2), so no further circle is needed.
1. By WW every allowed cusp has E8 + A1. Part 1 uses only K, so again K = E8 ⊕ ⟨2⟩ or E8 ⊕ ⟨½⟩.
2. The shifts now lie in ℤ². The A1 shifts are 3 or 4 classes of G/2G. With both lengths there are five combinations of densities. In all of them, and with one length, 5 divides the index of the E8 shift lattice (C).
3. L/5 has dimension 13 and is non-degenerate, as in step 3. A null line gives n_1 ≥ 10. Then the complement of Q, Q_2 in V̄ has dimension at least 8 and holds a null plane, which gives n_1 ≥ 12. So r_0 = 0.
4. Steps 4 to 6 work for n = 12, 13. With an integral null plane Λ close to one in 𝓥, all Q + M'λ with λ in Λ are W charges. The index then divides a power of M'. Contradiction.

*Consequence.* A d = 9 theory with N_V = 10 on a circle would be a d = 8 theory with N_V = 11. So YY needs only that WW's assumptions hold for the reduced theory. The condition ℓ^⊥/ℓ = L, step 2's transfer to L, and finding 3 all go away. The d = 8 list of WW becomes ≤ 5, 9, 10, 18. With the parity rule nothing changes.

This should get its own attack before it is used. II_{10,2} (N_V = 10) is not touched.

## 3. Attack points that failed

| Point | Result |
|---|---|
| 1. q in the rank 1 part | Impossible. For q = g, (q,K') is even. For q = 2g, q/2 is in K' (A) |
| 1. Canonical sublattices | {x : (x,K) ⊂ ℤ} = E8 ⊕ ⟨ab⟩ for every reduced a/b, squarefree or not. ab = 1 gives ⟨4⟩, the case m = 2 with D9 (A) |
| 2. Every m ≥ 2 | y² = 2 for odd m, 4 for even m. w is primitive, since y/2 is not in E8. Root counts 144, 132, then 112 or 128, rerun up to m = 30 (C); the formula covers all larger m (A) |
| 2. w^⊥ as a pair with Q | A root pairing to 1 with some vector lies at 2 in a hyperbolic plane that splits off, and the complement is unique. At odd p use Witt cancellation (A) |
| 3. Partial cosets for k = 1 | Not possible. A set closed under n → 2m − n that generates G is all of G (A, C) |
| 3. Root and double | Justified: Q and 2Q are massless on the same locus, and no compact Lie algebra has both as roots. It is essential: without it 65/8 loses the 5 (A) |
| 4. CHL lattice in d = 8 | Holds. With ℓ in U(2), ℓ^⊥/ℓ = II_{9,1}. With ℓ in U one gets U(2) + E8, which is not a plain circle on the d = 9 theory (A) |
| 5. n_1 ≥ 10, r_0 = 0 | Holds. ⟨Q,Q_2⟩ has determinant 3, a unit, so null lines lift to integral cusps (A) |
| 5. A W charge of both types | Harmless. Steps 2 to 5 use all norm 2 charges alike. Type matters only for Q in step 6, and Q_2 fixes it there (A) |
| 6. Lifting to ℤ₅ | Holds also for p = 5. For a transvection with nilpotent u, u³ = 0, the fifth power starts with 5 log u, which generates the Lie algebra (A) |
| 6. s∧v in the closure | Yes. s = Q/2 is in 𝓥 over ℤ₅, the element is unipotent, so its spinor norm is trivial. Q goes to Q + v (C) |
| 6. Choice of λ | {Q,Q_2}^⊥ has rank 9 and signature (8,1), so it has null vectors dense at 5. v is primitive in L_5, so scaling λ to be primitive costs only a unit (A) |
| 7. Circularity | None. The assumption says nothing on N_V. It is a real extra input: finite volume in d = 8 |
| 7. Known theories | For E8 + E8 both components have equal shifts. For CHL there is one component, so step 1 has nothing to compare. No contradiction (A) |

After reading attack96: its section 3 agrees with my rederivation. Its one weak spot is the sampling in dimensions 10 and 11 (finding 1).

## 4. Novelty (short searches, mostly summaries)

- The result in d = 9 is known: ranks 1, 9, 17 in [2008.11729](https://arxiv.org/abs/2008.11729), and the lattice in [2303.13585](https://arxiv.org/abs/2303.13585), under other assumptions.
- I found no earlier exclusion of N_V = 10 by comparing shift indices at cusps modulo 5, and none of N_V = 11 in d = 8 by this route. This is weak evidence only.
- The parity anomaly already excludes both N_V = 10 in d = 9 and N_V = 11 in d = 8. The gain is independence from it.

## 5. Ratings

| | Rating |
|---|---|
| YY, repaired version | 4 |
| Chain NN + OO + PP + RR + SS + SS′ + TT + WW + XX + YY | 5 to 6 |

YY removes one case that anomalies already exclude, with a clever but standard argument and one more assumption. The chain gives a uniform route to the bound, the ranks and the lattices. It rests on finite volume and on an F⁴ equation that is not fully proved in the literature, and its main results in d = 8 and 9 were known.
