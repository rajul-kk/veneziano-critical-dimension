# Referee report on paper/main.tex (Yang-Mills and the open superstring from a counting rule)

Marks: **[C]** computed here, **[H]** by hand, **[S]** read in the source.
Scripts, a few seconds each except the last: `check_ym.py`, `check_F.py`, `check_relations.py`, `check_span.py`, `search_tropical.py` (under 2 min).

## Verdict

**No fatal error. Both main theorems survive.** Three steps are asserted without the argument they need, and one table entry gives the wrong reason. All are repaired by a sentence or a citation. The larger risk with a journal is the strength of (R) and the missing literature, not the proofs.

**Overall 5/10. Novelty 4/10.** JHEP is realistic; Letters in Mathematical Physics is possible. Not PRL. CMP is a stretch while (R) has no independent motivation.

## Fatal

None found.

## Serious (missing or wrong steps; all repairable)

**S1. The one-leg relations generate all relations: wrong source, and essential. [S, C]**
- *Where:* proof of Theorem 1.1 ("which imply all field-theory relations [Feng:2010my]"); also sec. 4, first paragraph (dimension (n-3)! of the solution spaces).
- *Problem:* (R) only gives relations for one inserted leg. The proof needs that these, over all labels, leave (n-3)! solutions for every n. Feng-Huang-Jia say explicitly that the fundamental BCJ relation suffices "combining with U(1)-decoupling relation **and KK-relation**". KK is not a hypothesis here, and U(1) decoupling alone does not give KK. The string sources use the relations with several moved legs.
- *Is the claim true?* Yes. The one-leg relations have exactly 1, 2, 6, 24 solutions for n = 4 to 7, for kappa = 0 and for the string [C].
- *Repair:* cite Q. Ma, Y.-J. Du, Y.-X. Chen, "On Primary Relations at Tree-level in String Theory and Field Theory", JHEP 02 (2012) 061, arXiv:1109.0685. It claims exactly this, in both theories (I read abstract, introduction and the outline of sec. 3; I did not check its proof).
- *Optional self-contained proof for the string, using reflection [H, count C for n <= 8]:* put s_ij = -i*lambda*t_ij, with t_kl, t_ka, t_kb > 0 for the integrated legs k, l. Masslessness then fixes t_kc < 0 and the rest. If k is next to c, all partial sums of t from k have one sign. So for lambda -> infinity one of the two relations of k reduces to "this ordering = 0". Only (a,rho,b,c) and its reversals survive, 2(n-3)! orderings, and reflection halves them. This does not cover kappa = 0.

**S2. Theorem 3.1, step 1: "the A_h can be varied independently" is not shown. [H, C]**
- *Where:* sec. 3, step 1. Everything after it depends on it.
- *Problem:* the left amplitude is tested only against those h that the right amplitude A_h reaches. If these did not span all eight polarisations of P, the relations found could be more than the two of (R), and "by (R) these are all relations" would fail. For a right side with four or more legs, A_h is an unknown amplitude (n points need n+2, so this always occurs).
- *Repair, two sentences:* the three-gluon vertex, for generic polarisations of two on-shell legs, spans all D-2 polarisations of the third (rank 8 in D = 10, `check_span.py`). For more legs go to a massless pole of A_h and iterate; the rank at a generic point is at least that of the residue. This uses the massless clause of (P), which is already assumed.

**S3. The step "B is one object" needs the column relations of F. [H]**
- *Where:* sec. 5.1: "A change of the basis of columns is the field-theory change of basis, as for A^YM."
- *Problem:* from A^str = F A^YM in two bases one can compare the F's only if the vectors A^YM(rho), over all polarisations at fixed momenta, span (n-3)! dimensions. That is not stated, and it cannot be read off in D = 4 for all n. The whole of sec. 5.2 rests on changing the basis.
- *Repair:* F(sigma,rho) = sum_tau Z(sigma,tau) S(tau,rho), with Z the Parke-Taylor disk integrals. These obey the field-theory relations in tau by integration by parts, for every D. Add it to (F1) with a source (the review Mafra:2022wml covers it).

**S4. Table 1, line 4 (average of two strings): wrong clause. [C, H]**
- *Problem:* at n = 4 and n = 5 the average obeys exactly two relations. The coefficients depend on the s_ij only and follow the same rule for every labelling, because the average is a matrix in the s_ij times A^YM and (n-3)! = n-3 there. A reader who tests the stated reason at four or five gluons finds it false.
- *What fails:* at n = 6 the five insertions have rank 5, not 3 (singular values 1.4, 1.3, 1.2, 3.6e-5, 5.9e-6, stable under refinement; for equal alpha' the last two are 1e-17). So the number of relations fails. Independently, massless factorisation in (P) fails: at a three-particle pole, average(A4 A4) is not average(A4) average(A4).
- *Repair:* "(R): no longer two relations at n = 6; also factorisation in (P)".

## Minor

1. **Lemma 4.4 (limit of F), phase.** Dominated convergence with t = tau/|z| gives the limit of |z|^{s12} F, which still depends on arg z. That z^{s12} F has a limit M independent of arg z needs a rotation of the tau contour (allowed for |arg z| < pi/2). Also say that only closed subsectors are uniform. Otherwise the power count is right.
2. **Hypotheses stronger than what is used.** Simplicity and reality of the *massive* poles are assumed, but simplicity is never used in the main theorem, and reality only in Prop. 3.3. Simplicity comes out through A = FB. Say so; it strengthens the paper.
3. **Hypotheses missing from "What is assumed" in the introduction.** (a) No tachyons, which removes *every* massive pole of B and is the strongest single input after (R). (b) No other massless states: only gluons at massless poles. (c) (G2) and (G3) are bounds at complex z, separate from Regge growth; the paper's own last table line shows they are indispensable. The abstract's "softer than that of spin two" covers (G1) only.
4. **(G) quantifiers.** a must be allowed to depend on the momenta, and b, delta on n. State it; "finite order" should be defined (|A| <= exp|z|^N).
5. **(R) wording.** Define "one rule for all labels": relabelling carries the two-dimensional space of relations into itself, including cyclic rotation of (2,...,n), which the proof uses (the pair n,2). State the bound |B| <= n-3, since for |B| = n-2 the "locus" s_1B = 0 is everything. Say that "relations" hold at fixed momenta for all polarisations.
6. **"Exactly two" may be more than needed.** The rank induction of Prop. 2.2 uses mostly massless residues. If it can be run with the hypotheses instead of Yang-Mills theory, "at least two" would do. Worth trying.
7. **Prop. 4.1.** Say that the theorem is first applied for positive independent s_ij (i, j not c) and then continued. A reader will also want the one-line reason that every channel occurs exactly once in (4.2).
8. **Section 5.6, n >= 5.** The orbit dimension is a numerical input to a theorem. It is right: rank 8 with one level of brackets, and the little-group scaling of leg 1 lies in the span [C]. Give an exact rational point, or give the brackets.
9. **Prop. 8.1 (rank 5) and the checks in Appendix B.** Only `determinant.py` lies beside the paper. Provide the code or a data statement for the rest. The claim is confirmed independently: insertion rank 5, total rank 6, 25 channels [C].
10. **Theorem 1.2, D = 4, n = 4.** The locus with all lambda_i parallel has codimension *one* in four-point kinematics. So "passes all conditions away from the locus" hides that Delta_4 has a pole in codimension one there. It is not a violation of (P) as written (the locus is s = t = u = 0, not a generic point of a branch), but it deserves a clause; it is also the reason why n = 5 is needed.
11. **(P')** says "finitely many spins are exchanged", while (P) says nothing is assumed on massive factorisation. Put into (P') that the residue is a finite sum over states of products of two amplitudes.
12. **Corollary 7.2** is close to a restatement: the third case is defined as whatever remains. Call it a remark, or say so.
13. **Corollary 6.1 (gravity)** is a substitution into KLT. The text is honest about it, but the section title "a corollary for gravity" promises more.

## Citations

All arXiv numbers I looked up exist and match title and authors, including the 2026 ones.
- **Feng:2010my:** does not support the sentence it is attached to (S1).
- **Markov:1997, Theorem 6.1:** correct. It quotes Douai-Terao for Re(lambda) > 0.
- **Huang:2026hzr:** the result also assumes *finite spin at the first massive level*. The draft names only six-point consistency and dispersion relations.
- **Barreiro:2013dpa:** done explicitly for five, six and seven points only. The draft reads as general n.
- **Sung:2026kej:** described correctly. It is in four dimensions with maximal supersymmetry; add that.
- **Chen:2022shl, Chen:2023dcx, Boels:2014dka, Sheng:2026gxf, Remmen:2026zmd, Cao:2026ytl:** fair, from the abstracts.
- **Missing, a referee will ask for them:**
  - 2312.07652, Arkani-Hamed, Cheung, Figueiredo, Remmen, multiparticle factorisation and rigidity of string theory;
  - 2603.04485, Basile, Remmen, Staudt, higher-point constraints on stringy amplitudes, including superstring deformations;
  - 2406.02665, Cheung, Hillman, Remmen, uniqueness of Veneziano, spectrum as output;
  - 2605.11084, Wan and Zhou, analytic proof of four-point uniqueness from *monodromy*, dispersion relations and unitarity;
  - 2609.29919, Sung, six-point consistency, equally spaced spectrum as output;
  - 1612.02797, Arkani-Hamed, Rodina, Trnka, Yang-Mills from gauge invariance and singularities: the natural comparison for case (i);
  - 1109.0685 (S1).

**Prior result?** I found none that proves Theorem 1.1 or 1.2 (web search, and the INSPIRE lists of papers citing 2302.04895, 2310.10710, 2601.11705 and 1402.6356; not every full text was read). Closest: Boels-Hansen for the programme; the 2026 four-point and six-point papers for monodromy or an equally spaced spectrum as output.

## What was checked and holds

| Item | Result |
|---|---|
| Lemma 2.1 (region) | correct [H]; explicit momenta reproduced with `determinant.py` |
| Prop. 2.2 (non-empty) | induction, helicities, base case correct [H]; D = 10 rank 1, 2, 3, 4 for n = 4 to 7 [C]. A lower bound at four-dimensional momenta is enough for D = 10. Neighbouring r_k have determinant phi(sigma_j), so they are independent. u, v are regular where required |
| Theorem 3.1, step 2 | correct: once p_1, p_i, p_j are fixed, C and k are unconstrained relative to each other. The regularity clause is really needed and is used correctly |
| step 3 | nine independent variables; the 5-cycle determines the rest since five is odd [H] |
| steps 4 to 7 | correct [H] |
| Prop. 3.3 | correct; excludes every non-real kappa, imaginary included |
| Prop. 4.1 (determinant) | edges, infinity, volumes, critical values, degree-0 argument correct [H]; at n = 6 it agrees with exact integration at three points to 10 digits [C] (the paper tested n = 5) |
| Cor. 4.2 and both basis choices in sec. 5.2 | correct, every channel covered [H] |
| Lemma 4.3 and Appendix A | the count is right [H]; powers 1 (adjacent) and 0 (non-adjacent) for n = 4 to 7 in D = 10 [C] |
| Lemmas 4.5, 4.7, 4.8 | correct [H] |
| Sec. 5.3 (Hartogs) | the variety is smooth wherever P^2 is not 0, so it applies along the whole orbit [H] |
| Sec. 5.4 | Phragmen-Lindelof and the enlarging of a are sound; the left side uses the bound from the ordering (2,1) [H] |
| Sec. 5.5 | correct, D = 5 included (three-dimensional little group) |
| Sec. 5.6, n = 5 | normality, codimension five, helicity selection and the pole of G correct [H]; F on residue vectors fine because the four-point space is one-dimensional |
| Prop. 7.1 (planarity) | correct, complex kappa included [H] |
| Table 1, other lines | correct |

## Writing

Clear and unusually candid. The introduction is honest on (R) and mostly on (G); see minor 3 for what it leaves out. "Counting rule" undersells the hypothesis: it is a count *plus* dependence on s_ij only *plus* one rule *plus* regularity at crossing channels, for all n. The abstract says "one regular rule", which few will decode; the body's "monodromy with unknown phases" is the better phrase and belongs in the abstract. Some statements that carry weight are compressed to one clause (S1 to S3), and these are exactly the ones a referee stops at.

## Earlier reviews

Consulted after the above. attack104 asked that b be one number for all small s_12, that the complex-z clauses be stated, and that all orderings, null directions and polarisations be covered. All of that is in the draft. No agreed repair that I found was lost; I read reports 104 to 106 and searched the source notes, not all fifty reports.

## Scores

- **Overall: 5/10** (6 after S1 to S4 and the literature are fixed).
- **Novelty: 4/10.** New: an all-n uniqueness theorem for gluons with proofs, relations derived from their number, and the determinant argument that removes the massive poles. Limiting: the hypotheses are close to string monodromy in form, (G) sits outside real kinematics for n >= 5, and the tools are known.
