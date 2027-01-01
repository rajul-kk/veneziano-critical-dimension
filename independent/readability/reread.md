# Second readability reading: main.pdf (19 pages)

Readers: **A** = PhD student with QFT, some amplitudes. **B** = working amplitudes researcher.
Basis: all 19 pages rendered at 90 dpi, with `paper/main.tex`. The list below was formed before `report.md` was opened.
Not checked: cited theorems (Varchenko, Douai-Terao, Varchenko determinant, the references), the Lean file, and the ancillary scripts were read in part but not run.

## Verdict

| | A | B |
|---|---|---|
| Readable by a human? | Yes, except parts of Section 4 | Yes |
| Follows step by step? | With effort; not in 4.1 (determinant) | Yes, with a pencil |
| Score | 5.5/10 | 7.5/10 |

I found **no real gap**: no step where I could show that the conclusion does not follow. The remaining trouble is a few overstatements, terse steps, one undefined extension of F, and reused letters. No circularity.

## Remaining problems, most important first

### Sentences that are false or claim too much

1. **p.15, 8.1.** "The average of two strings shows that (R) cannot be tested with fewer than six gluons". The reason given only shows that the *number* of relations is automatic up to n=5. (R) also contains (R1)-(R3), and nothing is said about them. (The earlier report suggested this wording; it goes too far.)
   Fix: "shows that the number of relations in (R) is automatically two up to n=5".
2. **p.16, 8.2.** "It shows that (R) at n legs could follow from minimal rank only through constraints from more than n legs." The sentence before says the example has bad high-energy behaviour. An n-leg growth condition could therefore still do it.
   Fix: "minimal rank, planar poles, Yang-Mills residues and relabelling symmetry at n legs do not imply (R)".
3. **p.16, Prop. 8.1.** "This was computed ... in floating-point arithmetic and exactly modulo a prime." **p.17, App. B:** "The programs for the two exceptions ... are attached". `trees.py` does the six-point example in floating point only; the one program with modular arithmetic is `relations.py`, which is for Lemma 4.1. I did not find the exact computation among the ancillary files. It matters because the proof rests on a rank.
   Fix: attach it.
4. **p.16, 8.2.** "By Theorem 3.1, (R) for all n implies this." Theorem 3.1 fixes the one-leg coefficients only. The (n-3)! bound needs Lemma 4.1 too, and Theorem 3.1 also needs reflection, the massless poles and D=10.
5. **p.17, App. B.** "The other steps are not formalised. These are ..." reads as a complete list. It omits Lemmas 2.1, 4.8, 4.9, Propositions 2.2, 3.3, 7.1, 8.1 and Sections 5.1, 5.2, 6.
   Fix: "These include".
6. **p.3, Relation to earlier work.** "The differential equation in our Theorem 3.1 is of the same type." Theorem 3.1 states no differential equation; it is in Step 6 of the proof.
7. **p.3, same section.** "imposing field-theory relations on one colour ordering, or self-consistency ..., forces string monodromy or the field-theory relations." One cannot tell what is forced on what (field-theory relations seem to force field-theory relations).
   Fix: say on which ordering they are imposed and on which the conclusion holds.

### Missing definition

8. **p.8, (4.2) and p.11, 5.1.** F(sigma,rho) is defined only for orderings sigma with the integrated points in (0,1), that is rows (a,sigma,b,c). Yet 5.1 says "F(sigma,rho) obey the monodromy relations in sigma" and changes "the basis of rows", and Theorem 1.1 writes A_n(sigma) = sum F(sigma,rho) A(rho) with no restriction on sigma.
   Fix: one sentence after (4.2): for any other ordering the same integrand is integrated over the corresponding region of the real line. Also say that factors with y_c = infinity are dropped.

### Terse steps (all can be filled; each needs one sentence)

| Page, place | Quote | What is missing |
|---|---|---|
| p.4-5, Prop. 2.2 | "For (R), two relations are known" | (R1) and (R2) are not mentioned. |
| p.5, Step 1 | "such that the r_k of the slots of B are finite" | The r_k of the *other* slots must be finite too, or their terms could contribute to the residue. They are, since u, v are regular. |
| p.6, Steps 2 and 4; p.7 | "is the same function for all n"; "by relabelling the rule holds there too" | (R2) is what is used and is never cited in the proof. |
| p.7, Prop. 3.3 | "By Theorem 3.1, sin(ks)A(1234) = sin(ku)A(1324)" | It combines the two relations and reflection. |
| p.10, Lemma 4.5 | "An explicit s_2j appears in the combination s_2j dy_j/(1-y_j)" | Each explicit factor is a sum over m; the other terms s_mk/y_mk are not discussed (they are O(1/t) and dy cancels it). M is never written. |
| p.10, Lemma 4.6 | "have positive real part, and Stirling's formula bounds 1/det F" | Positive real part is not enough; the Gammas must be paired into quotients, as in the strip paragraph. "Im z >= Y": Y is not introduced. |
| p.10, Remark 4.7 | "The other clauses follow by relabelling." | Clause (ii), exchange of q and q-tilde, is not a relabelling; it follows from the symmetry of R under c and d. |
| p.11, Lemma 4.8 | "there is one, because J is not a single leg" | Needs: neither J nor its complement is a single leg. |
| p.12, 5.3 | "the variety of momenta is smooth along the orbit ... what is left of the singular set" | The variety is never defined; "what is left" is not said. |
| p.12, 5.4 | "which is irreducible and hence connected" | Asserted. |
| p.13, 5.6 | "Let A3*w be the vector over the five-point orderings that equals A3(i,j,.)w" | F acts on basis components (two of them), and the sign of A3 depends on the order of i and j. |
| p.9, Prop. 4.2 | "bounded chambers", "edges", "critical values", "normal arrangement" | Not explained. A stops here; B takes the theorem on trust. Add one n=4 or n=5 illustration. |

### Letters reused inside one proof or one argument

| Where | Clash |
|---|---|
| p.7-8, Lemma 4.1 | D = dimension ("D>=4") and D_xy; k = slot index in r_k, Sigma_k and also the soft leg. |
| p.10, Lemma 4.5 | kappa_T while kappa = pi is the monodromy constant in force. |
| p.10, Lemmas 4.5-4.6 | a = leg 2 ("a=2") and a > 0 the half-plane bound. |
| p.10 and 12, (2.2), (G), 5.4 | b, b_j, b'_j from (2.2); b the growth exponent; b' a new exponent in 5.4; b = leg n. |
| p.15, Prop. 7.1 | k = slot index in Sigma_k, then "the k legs in one arc". |
| p.13, 5.5-5.6 | <eps1, R eps3> looks like a spinor bracket; R is an isomorphism while R is also the region; g a function (5.5) and a GL(3) element (5.6). The isomorphism R can be avoided: Delta = (eps1.eps3) g in a transverse gauge. |
| p.12-13 | Y = bound on Im z (5.4) and the symmetric function Delta/s13 (5.5). |
| p.16-17, App. A | A = background field and amplitude. |

### Layout

- p.1 "[AUTHOR]" and p.19 "[Affiliation]" are placeholders.
- p.15-16: Table 1 floats into the middle of a sentence ("any matrix in the s_ij / [table] / that acts on a basis"), and the text discusses "the last line" before the table is seen.
- No text outside the margins seen.

## Section by section

| Section (pages) | A | B | Where lost |
|---|---|---|---|
| Abstract, 1 (1-3) | yes | yes | earlier-work sentences (6, 7). |
| 2 Setting (3-5) | with effort | yes | A: (R3); second half of Prop. 2.2 (rank induction). |
| 3 Theorem 3.1, Prop. 3.3 (5-7) | with effort | yes | A: Step 1 claim and Step 2; Steps 4-7 read well. |
| Lemma 4.1 (7-8) | with effort | yes | the letters D and k. |
| 4.1 F and det F (8-9) | no | with effort | (F0)-(F3), Prop. 4.2. |
| 4.2 growth (10) | with effort | yes | Lemma 4.5, first paragraph. |
| 4.3-4.4 (11) | with effort | yes | A: s_ab=0 paragraph. |
| 5.1-5.3 (11-12) | with effort | yes | rows of F; Hartogs sentence. |
| 5.4-5.5 (12-13) | with effort | yes | |
| 5.6 D=4 (13-14) | with effort | yes | A*w notation. |
| 6 (14) | yes | yes | |
| 7 (14-15) | with effort | yes | "arcs" must be pictured. |
| 8 (15-16) | yes | yes | items 1, 2, 4. |
| App. A (16-17) | with effort | yes | dense; no diagram. |
| App. B (17-18) | yes | yes | items 3, 5. |

## Logical order

The introduction tells it: two halves (Theorem 3.1, then Theorem 1.2), the idea A = FB, and a plan that says which lemma serves what. Not announced there: Appendix A in the plan, and that in D=4 the case n=4 is closed through n=5 (said only at the start of Section 5). The forward references in Prop. 2.2 (to 4.4-4.7 and (3.5)) do not use Prop. 2.2. The D=4 step uses from four points only the form (5.2), and says so. **Nothing circular.**

## The 16 findings of the earlier report

| No. | Subject | Status | Location now |
|---|---|---|---|
| 1 | Corollary 4.3 had no proof | fixed | p.9, proof of Cor. 4.3 |
| 2 | Theorem 3.1 Step 1 compressed | fixed (one small point: finiteness of other r_k) | p.5-6, (3.3) and "Proof of the claim" |
| 3 | 5.6, n=5 | fixed (A*w still loose) | p.13-14, (5.3) |
| 4 | Relations of Theorem 1.2 not written | fixed | p.2, (1.1) |
| 5 | F_n(alpha') undefined | fixed (rows of F: new item 8) | p.1, Theorem 1.1(ii) |
| 6 | Abstract misstated hypotheses (a-e) | fixed | p.1; p.2-3, "What is assumed" |
| 7 | Step 2 compressed, P' undefined | fixed | p.6, Step 2 |
| 8 | 5.3 contradicted 5.6 | fixed | p.12, 5.3 |
| 9 | Appendix A undefined terms | fixed | p.16-17 |
| 10 | Lemma 4.1 last step | fixed | p.8, part (b); statement p.7-8 |
| 11 | Unreferenced cohomology fact | fixed | p.9, "Change of forms", ref. [33] |
| 12 | No roadmap | fixed | p.2, "Plan of the paper" |
| 13 | Notation overloading | partly: z versus worldsheet positions fixed (now y_j); other clashes remain | table above |
| 14 | Lemma 4.9 invertibility | fixed | p.11, "P is off shell" |
| 15 | D<=10 unexplained | fixed | p.2, after Theorem 1.2 |
| 16 | Lemma 4.5 first paragraph | partly: rewritten and readable, but only the s_2j term is treated and the limit is not displayed | p.10 |
