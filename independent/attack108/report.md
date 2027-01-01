# Attack on the rewritten draft (paper/main.tex, 30 Dec 2026 15:46, 634 lines)

Only the new or changed text and the new Lean files were attacked. Marks: **[C]** computed here (`check_new.py`, seconds), **[L]** Lean run here, **[H]** by hand.

## Verdict

**No fatal and no serious error.** No restatement changed a theorem into something false. Eight minor points, all repaired by a clause. **Overall 6/10. Novelty 4/10.**

## Findings (all minor)

| # | Where | Problem | Smallest fix |
|---|---|---|---|
| 1 | Remark 3.2, "To find the coefficients at n points the proof uses (R) at n+2 points" | False for n = 4 and 5. Steps 3, 5 and 6 fix T at n = 6, and Step 2 for n = 6 needs 8 legs. The old text had the same slip. The theorem assumes (R) for all n, so nothing breaks | "uses (R) at n+2 points for n >= 6, and at up to 8 points for n = 4, 5" |
| 2 | Appendix B, "The other steps are not formalised. These are ..." | Reads as a complete list and is not. Missing: Step 5 after the factorisation (sign, zero at 0, oddness), the determinant values used in Step 6, Prop. 2.2, Prop. 3.3, Sections 5.1 and 5.2 (choice of basis), Lemmas 4.8 and 4.9, Prop. 7.1. LEDGER.md does list the Step 5 remainder | "These include ..." and add Step 5 (sign, oddness), 5.1, 5.2, Prop. 3.3, Prop. 7.1 |
| 3 | Theorem 1.1 (ii), Theorem 1.2 | The range of sigma is not stated. (4.2) defines F(sigma,rho) only for sigma in a basis (integrated points in (0,1)) | "for sigma in the same basis; the other orderings follow from the monodromy relations" |
| 4 | Hypothesis (G), last sentence "the same (i) ..., (ii) ..., (iii) ..." | Section 5.4 uses the clauses together: near z = 0 it needs ordering (2,1), sign change and exchanged null directions at once. The text can be read as one at a time. No gap: R is symmetric under the exchange of q and its partner, and the sign change is the relabelling 1<->2, so (iii) contains the combinations [H] | "in any combination" |
| 5 | (R1), "The r_k depend on the s_ij only" | The r_k are defined up to GL(2), which may depend on anything | "can be chosen to depend on" |
| 6 | Section 8.1, "(R) cannot be tested with fewer than six gluons" | Stronger than its reason. The reason given (any matrix in the s_ij leaves two relations up to n = 5) concerns the number of relations only. (R2) and (R3) are not automatic for "any matrix" | "the number of relations in (R) cannot be tested ..." |
| 7 | Abstract, gravity sentence | "two such factors" omits that both must have the relations, and the alpha', of the kernel. Corollary 6.1 says it | "built with the matching kernel from two such factors" |
| 8 | Ancillary `Gluon.lean` | Its header tells the reader to run `prove.py`, which is not in the list of ancillary files. The Lean and Mathlib versions are not given, so the check cannot be repeated from the paper | Give the versions (toolchain v4.37.1, Mathlib commit), and drop or attach `prove.py` |

Cosmetic: tendim/BOUND.md still says "E6 and E7 fail (computed)", while LEDGER.md now says Lean.

## Item by item

**1. Section 3, Step 1: holds.** [H, C]
- Frame: take r = (1,0), (0,1) for the first two slots of B. The rest are finite around the whole cycle, because (R3) covers every three consecutive slots. The slots outside B are thus finite too and drop out of the residue.
- Three bullets: the spans modulo P are 1, 7, 8 for D = 10, as claimed (1, D-3, D-2), and w.P = 0. The first bullet needs D >= 5, which is fine for D = 10.
- Induction through Q: at fixed eps_x the rest spans all polarisations of Q, and the rank at generic points is at least that of the residue. The case |B| = n-3 leaves two other legs, which is the base case.

**2. Step 2: holds, n = 5 included.** [H, C]
- Explicit null momenta for 5 legs in 7 with prescribed s_1k and s_jk exist in D = 4 and D = 10 (violations 1e-13). Three linear conditions and one quadratic one leave solutions for D >= 4.
- |B| = n-2 and |B'| = 3 respect the bound of (R3) at n+2 legs. C has n-4 >= 1 legs, so the channels do cross.
- For n = 5 both sides are the same function by (R2), at different last two arguments, and the conclusion follows.

**3. Restated hypotheses and theorems: no change of content found** beyond findings 3 to 5. (1.1) is the pair (cos, sin) with alpha' = kappa/pi; its limit alpha' -> 0 is as stated; n = 3 is consistent. The remark on D <= 10 is right: the proof does not use the bound, and gluon trees in the reduced theory exchange only gluons at massless poles.

**4. Section 4: holds.**
- Lemma 4.1, last step: the new double sum is right. The terms with x other than i, y vanish by (a), and x = y vanishes because D_yy = 0. n = 4 is included. [H]
- Cor. 4.3: the split by a and b covers every channel, and each enters one Gamma factor only. [H]
- Prop. 4.2, homogeneity: scaling s maps the relations into themselves and both bases have degree n-3, so the change of basis has degree 0. That these relations generate all of them is quoted, not checked.
- Lemma 4.5: the combination s_2j dy_j/(1-y_j) has the stated limit. Extra powers of tau cancel the extra phases. Pair weights are (n-3)! for n = 4 to 8. [H, C]
- Lemma 4.6: the arguments differ by the real number kappa_T, so the exponentials cancel. One quotient falls as |z|^(-0.45) for kappa_T = 0.45, while a single 1/Gamma is 10^679 at |Im z| = 1000. [C]
- Lemma 4.9, off-shell remark: the limit matrix has rank 1, 2, 6 for n = 4, 5, 6, that is full, and C falls exactly as 1/z. [C]

**5. Section 5: holds.**
- 5.3, codimension one: for n = 4, D = 4 the locus has dimension 11 of 12. For n = 5, D = 4 it is 14 of 16. For n = 4 and D = 5, 6, 10 the codimension is 2. [H]
- 5.5, n = 4: the ratios s13 : s14 : s12 follow from the poles of each ordering, so Y is symmetric. [H]
- 5.6: (5.3) is linear in w on a one-dimensional space, so the Yang-Mills case implies it. The first sum in the residue of B is zero. Delta_4 on [12] = 0 grows as 1/eps towards the parallel locus while [15] and <12> stay finite, so the contradiction is real. Using only the form of Delta_4 avoids circularity. [H, C]

**6. Appendix A: the count holds with the definition of type q.** [H] The remainder of the propagator, of order 1/z, may also carry q at one end. Whether or not this end is called type q, at most one end per vertex is, and the bound 1 + (e-m)/2 stands. `trees.py` reproduces powers 1 and 0 for n = 4 to 7. [C]

**7. Lean.** `Gluon.lean` (15 theorems) and `Rank.lean` (13) compile with the three standard axioms only. [L] The copy in paper/ is identical to the one in lean/.

| Theorem | Statement against the table | Hypotheses |
|---|---|---|
| `u_factorises` | matches | satisfiable by phi(t)/phi(s); derived in Step 5 |
| `functional_equation` | matches; it is the Pluecker identity | the six determinant values are inputs, derived by hand in Step 6 |
| `sine_of_functional` | matches; c = 0 allowed, as "a multiple" says | holomorphy near 0 comes from Step 5 |
| `recursion_solved` | matches: a = r_0, and b is fixed by r_1, which gives both existence and uniqueness | phi(sigma_k) not 0, generic |
| `soft_count` | matches with m = n-3, dim V = (n-4)! | one t_x not 0 |
| `det_regular` | matches "given (4.4) and the list of factors"; which channels are special is not formalised, as the table says | as in Cor. 4.3 |
| `invariant_form` | matches: complex SO(n), n >= 3 | none beyond invariance |
| `rigid` | matches, and is stronger (dimension 2 is enough) | as derived in 5.5; for n = 4 apply it to Y |

- `root_sum_a`, `no_type_a`: correct for all ranks >= 2. The witness is a null vector in the sum-zero space.
- `no_e7_e6`: the lists have 240, 126 and 72 roots. The null vector lies in both subspaces, and the imaginary part of the sixth power sum is not 0. That these lists are the systems E7 and E6 is standard and not itself formalised.
- **The LEDGER claim on Lemma 3 is right for its algebra**: A (rank >= 2), D, B, C, BC (rank >= 3), E6, E7. The classification of reflection groups, one weight per orbit of lines, and the trivial cases (B = 0, rank <= 8) stay by hand. LEDGER marks the reflections step so.

**8. Gravity: honest.** Corollary 6.1 is a substitution into KLT and the remark after it says so. Only finding 7.

## Not checked

- Quoted theorems (Douai-Terao, Esnault et al., Varchenko, KLT, disk integrals) were not reread.
- (5.3) was argued, not integrated numerically. The determinant (4.4) was not recomputed; attack107 did that.
- Unchanged passages were read for consistency only. Two web searches found no earlier all-multiplicity result of this kind; this is not a complete literature check.

## Scores

- **Overall 6/10** (attack107 recheck: 6, lower end). The proofs are now readable and complete enough for a referee. The strength of (R) and (G) still limits the paper.
- **Novelty 4/10**, unchanged. Rewriting and formalising algebraic steps add reliability, not new content.
