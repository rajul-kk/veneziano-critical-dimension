# Nine dimensions without anomalies

By hand, with a small check: `python -B -X utf8 ninerank.py` (seconds). Builds on WW and XX in [RANKS.md](RANKS.md) and on SS′ and TT in [BOUND.md](BOUND.md). A hostile review ([attack96](../independent/attack96/report.md)) found two gaps in the first proof. Part 2 below is the repaired proof from that review, rederived here. A second hostile review ([attack97](../independent/attack97/report.md)) found no serious gap in it. Its small repairs are included. Theorem YY′ was found there. It survived its own hostile review ([attack99](../independent/attack99/report.md)), whose repairs are included. Ratings: YY 4 to 5, YY′ 4. That N_V = 10 is nearly excluded, with the ratio 15/8 as the only escape, was found in [attack95](../independent/attack95/report.md).

## Theorem YY

*Take d = 9 with the assumptions of WW. Let B1 and B2 also hold for the same theory on one circle without a twist, in d = 8, with some charge lattice L' in which the null vector ℓ of the circle has ℓ^⊥/ℓ = L. Then N_V ≤ 4, or N_V = 17 and L = II_{17,1}, or N_V = 9 and L = II_{9,1}.*

No anomaly is used. The assumption on the circle goes beyond WW and XX. It contains a T-duality of the circle, because finite volume in d = 8 does not follow from finite volume in d = 9. It is needed only in step 2 of Part 2. Known theories have N_V = 17, 9 and 1, with these lattices for 17 and 9.

*Proof.* By WW and XX only N_V = 10 is left to exclude. There every cusp has the root system E8 + A1.

**Part 1 (the lattice).**
1. Let the roots of E8 have norm 2 and take Q in E8. For all charges X and W charges R, 2(X,R)/R² is an integer. So K = E8 ⊕ ⟨t⟩ with a positive rational t. The W charges of A1 lie over ±g, over ±2g, or over both, where g generates ⟨t⟩.
2. By step 1 of XX every lattice K' with a vector q occurs at a cusp if (K',q) is in the genus of (K,Q). By WW K' = E8(a) ⊕ ⟨t'⟩. Here q lies in E8(a): at the prime 2 (Q,K) is everything and Q/2 is not in K, and neither g nor 2g has both properties when its norm is 2. So a = 1, and comparing determinants gives t' = t. So the genus may contain no class but K itself, among those with a root like Q.
3. *Even t = 2m, m ≥ 2, is excluded.* Complements w^⊥ of primitive vectors w of norm −2m in II_{9,1} = E8 ⊕ U are in the genus of E8 ⊕ ⟨2m⟩. Let U be spanned by null vectors e, f with (e,f) = −1. Take w = 2e + nf + y with y in E8, y² = 2 or 4, and 4n = 2m + y². One of the two choices works for each m. A vector v = αe + βf + x in w^⊥ with v² = 2 satisfies

   |x − αy/2|² + α²m/2 = 2.

   For α = 0 these are the roots x of E8 with (x,y) even, and β = (x,y)/2: 128 roots (E7 + A1) or 112 (D8). For α ≠ 0 there are more only for m = 2 (32 more, D9) and m = 3 (4 more, E7 + A2). So w^⊥ has at most 144 roots, and E8 ⊕ ⟨2m⟩ has at least 240. So w^⊥ is another class. The roots of D8 or E7 lie in it like Q.
4. *All other t except 2 and ½.* Let t = a/b in lowest terms. The sublattice {x in K : (x,K) ⊂ ℤ} is E8 ⊕ ⟨ab⟩. If ab is odd, its even sublattice is E8 ⊕ ⟨4ab⟩. Both constructions are canonical. So another class of the smaller lattice gives another class of K. By step 3 this happens unless ab = 2.

**Part 2 (t = 2 and t = ½).**
1. *The index is divisible by 5.* Let Q be a W charge of E8 at a cusp λ. The shifts of the E8 roots form ℤ n_E λ. By Lemma 2 both components give the same c. E8 gives 15/n_E. The A1 roots have norm 2, 8 or ½.
   - One length: their shifts are all multiples of some n_A, and they give 8/n_A, 512/n_A or 1/(8n_A). So 15 divides n_E.
   - Both lengths, over g and 2g: a root and its double are never massless together. With the reflections this leaves one case, 15/n_E = 33/(8n), or 64 times this. So 5 divides n_E.
2. *Classes.* L' has signature (11,2), so Γ' contains a congruence subgroup (Kneser, for spin groups of Witt index 2 or more). The vectors of norm 2 in L'_p are compact and the orbits of a small open group are open, so one M serves for all orbits. M is taken divisible by 5. By strong approximation for the spin group of Q^⊥, the W charges of norm 2 in L' are a union of classes modulo some M, among the vectors of norm 2. Write ℓ^⊥ = L ⊕ ℤℓ. The W charges in ℓ^⊥ are Q + nℓ, with Q a W charge in d = 9 (step 1 of WW). So the W charges of norm 2 *in L* are a union of classes modulo M. L' is not used again. (In d = 9 itself the real rank is 1, and Γ need not contain a congruence subgroup.)
3. *Modulo 5.* L/5 is a non-degenerate space of dimension 11. Indeed L = E8 ⊕ P as in step 4 of XX. Choose at 5 a null line in E8 orthogonal to Q. The quotient H³ ⊕ P_5 belongs to a cusp, so it is E8 ⊕ ⟨t⟩ at 5, and P_5 is unimodular. Fix two W charges Q, Q_2 of norm 2 at 60°, of E8 type at some cusp. Join W charges of norm 2 if their product is not 0 modulo 5. Let V be the span modulo 5 of the connected component of Q, r_0 the dimension of its radical, and V̄ the quotient, of dimension n_1.
   - At any cusp λ orthogonal to Q and Q_2 both lie in E8, since they are at 60°. The lifted E8 lies in V, is orthogonal to λ and is non-degenerate modulo 5. So n_1 ≥ 8.
   - So V̄ ∩ ⟨Q,Q_2⟩^⊥ has dimension at least 6 and contains a null line. A null line of L/5 orthogonal to Q and Q_2 comes from a cusp λ. The lifted E8 there embeds in λ^⊥/λ inside V̄, so 8 ≤ n_1 − 2. With n_1 + 2r_0 ≤ 11 this gives n_1 = 10 or 11 and r_0 = 0.
4. *The group.* Choose W charges R_1, …, R_n (n = n_1) in the component, a basis of V modulo 5, with a connected graph, which contain the simple roots of an E8 and with it Q, Q_2. Their reflections generate an irreducible reflection group on V over 𝔽_5 that contains W(E8). By the classification of such groups (Wagner; Zalesskii and Serezhkin) it contains the commutator group Ω(V). The other possibilities in these dimensions are the symmetric groups and the monomial groups, and they contain no W(E8). (attack97 replaces the classification by a direct argument: a complete computation in dimension 9, and a step by hand from each dimension to the next.)
5. *Lifting.* Let 𝓥 be the span of the R_i over ℤ_5. The closure of the group in O(𝓥) contains the kernel of the spinor norm in SO(𝓥) (true for primes p ≥ 5 once it holds modulo p). The finite simple group belonging to Ω(V) is not a section of the groups O(L_p) for p ≠ 5. So (Goursat) the closure in the product over all p dividing M contains elements that act like any given element of this kernel at 5 and trivially at the other primes.
6. *Contradiction.* Choose a primitive null vector v in 𝓥 orthogonal to Q, and s = Q/2. The shift s∧v is such an element. It takes Q to Q + v, up to sign. Choose an integral primitive null vector λ orthogonal to Q that is close to a multiple of v by a unit at 5. Let M' be the part of M prime to 5. Then Q + M'λ has norm 2 and is, modulo M, the image of Q under the group. So it is a W charge by step 2. At the cusp λ, n_E then divides M', so 5 does not divide n_E. This contradicts step 1, if Q is of E8 type at λ. For this choose v, and then λ, orthogonal to Q_2 as well. ∎

## Theorem YY′ (eight dimensions)

*Take d = 8 with the assumptions of WW, and no further circle. Then N_V = 11 is excluded. So N_V ≤ 5, or N_V is 9, 10 or 18.*

*Proof.* L has signature (11,2) and every allowed cusp has the root system E8 + A1, by WW.
1. Part 1 uses only K, so K = E8 ⊕ ⟨2⟩ or E8 ⊕ ⟨½⟩.
2. The shifts now lie in a lattice of rank 2. The shifts of A1 are 3 or 4 classes of G/2G, or a combination of two lengths. In every case 5 divides the index of the E8 shifts (computed in attack97).
3. Step 2 of Part 2 holds for L itself. L/5 is non-degenerate of dimension 13: L = E8 ⊕ P with P of rank 5, and a null plane at 5 in E8 orthogonal to Q has the quotient H² ⊕ P_5, which belongs to a cusp.
4. Cusps are null planes here. ⟨Q,Q_2⟩ has determinant 3, so its complement at 5 is unimodular of rank 11, and every null line in it lies in a null plane in it. Its rational null planes are dense in the 5-adic ones, and each is an allowed cusp. Now n_1 ≥ 8 as before. A null line of V̄ ∩ ⟨Q,Q_2⟩^⊥, completed to such a plane, gives n_1 ≥ 10. Then this space has dimension at least 8 and contains a null plane, which gives n_1 ≥ 12. With n_1 + 2r_0 ≤ 13, r_0 = 0.
5. The reflections generate a group that contains Ω(V), for n = 12 and 13 too. In dimension 9 this is computed. One dimension more: let Ω(X) be in the group and R = a + w a reflection vector with a in X and w ≠ 0 orthogonal to X. If w² = 0, a second vector R' and a reflection give one with w² ≠ 0 (attack99, finding 2). Ω(X) is transitive on the non-zero vectors of a given norm. So the reflections of R in a' + w have w-coefficients 1 − (a,a') − w², which take every value, and all vectors of norm 2 in X + R are reached.
6. Lifting as in step 5 of Part 2. At 5 use u(x) = (x,a)b − (x,b)a with a, b spanning a null plane. Then u² = 0, and the fifth power of any lift of 1 + u is 1 + 5u modulo 25. A Sylow 5-subgroup of GL_13(𝔽_p), p ≠ 5, has derived length at most 2, that of Ω(V) at least 3. So the simple group is not a section of O(L_p).
7. Let 𝓥 contain a null plane orthogonal to Q and Q_2, and let Λ be a cusp orthogonal to Q and Q_2 that is close to it at 5. As in step 6 of Part 2 all Q + M'λ with λ in Λ are W charges. So the index of the E8 shifts divides M'², which contradicts 2. ∎

YY follows from this without the condition ℓ^⊥/ℓ = L: a theory in d = 9 with N_V = 10 becomes one in d = 8 with N_V = 11. B1 and B2 are still assumed in d = 8, for some lattice L'. B2 means that charges under the B-field on the circle exist, so wound strings.

The parity rule already excludes N_V = 11. The gain is that no anomaly is used.

**What excludes it.** Not the equation, finite volume or the lattice alone. The lattice 2U ⊕ E8 ⊕ A1 has signature (11,2) and is 2-reflective ([2301.11536](https://arxiv.org/abs/2301.11536)). The averaged equation has a solution there if a charge of norm ½ counts 56 times: 15 = 8 + 56/8. This is the heterotic theory where E7 is unbroken, with its charged matter. The proof excludes it because each W charge counts once, and because Q and 2Q are never massless together.

The method stops here. In d = 7 the A1 shifts can fill 5 of 8 classes, and the factor 5 is lost.

## What is new and what is not

- That the known values 1, 9, 17 are the only ones is claimed in [2008.11729](https://arxiv.org/abs/2008.11729) (cobordism, parity, anomalies) and, with the lattices, in [2303.13585](https://arxiv.org/abs/2303.13585) (Swampland conjectures). 2008.11729 asks for a reason for the lattice to be self-dual. Here the reason is the F⁴ equation, finite volume and one W boson.
- The mathematics is standard.

## Weak points

- The weak points of WW, above all finite volume, here also after reduction on a circle.
- Kneser's theorem in step 2 is quoted. The original was not read.
- Nothing is said for N_V ≤ 4.
- In d = 8 the same method cannot settle N_V = 10: II_{10,2} passes at every cusp and is no known theory (attack95).
