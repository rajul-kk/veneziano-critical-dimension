# Hostile review of Theorems 35 and 43

**Verdict.** Theorem 35 is correct as stated, given the quoted facts L1 to L3 and steps 1 to 4 of Theorem 34. It is free of supersymmetry, including at four gluons. Theorem 43 is correct given Theorem 39. I found no counterexample. One remark is false, one hypothesis is too strong, one clause is unnecessary, and the summary omits needed assumptions.
This review was made by a model of the same family as earlier session reviews, so it is not fully independent.

Labels: **computed** = `check.py`; **by hand**; **read** = in a source.

## Findings, most severe first

### 1. The summary of Theorem 43 leaves out assumptions it needs (moderate, wording)
- **Where:** `RESULTS.md`, "The combined statement"; the title of assumption 2 and the "Input and output" paragraph of Theorem 43.
- **What:** "Two relations, no tachyon, Yang-Mills at low energy, soft growth" is not enough. The heterotic single-trace amplitudes satisfy that list in its usual sense: they obey the field-theory relations, have no tachyon and are Regge-soft. But A(1234) has poles at s_13 = -1, -2, ... (computed). They are excluded because N2 says all poles are planar. The complex half-plane clause of M4 also excludes them if read literally, because these poles lie on the positive boost axis (computed). Neither clause is visible in the title of assumption 2 or the list of inputs.
- **Also missing there:** the relation coefficients are one universal function for all labels, regular where two channels meet; the growth bound is for complex boosts; only the gluon is exchanged at every massless pole, with the exact Yang-Mills vertex. So the absence of F^3 is an input.
- **Repair:** list these in both places. `RESULTS.md` already says this about planarity in a later paragraph.

### 2. The softness assumption quietly contains the string slope, and need not (moderate, improves the theorem)
- **Where:** M4, and assumption 3 of Theorem 43, "with slope kappa/pi".
- **What:** the bound z^(beta - (kappa/pi) s_12) ties the Regge slope to the constant in the relations. A reader can object that part of "one common alpha'" is put in by hand.
- **Repair (by hand):** the slope can be dropped. Step 4 needs the powers of Delta below 2 only on an open set of kinematics. The region s_ij > 0 can be scaled so that s_12 is as small as wanted. Assume O(z^b) with b < 2 for small s_12 > 0, or any slope a with beta < 2. Then B = F^-1 A is O(z^(b + (kappa/pi) s_12)), still below 2 for small s_12. The Laurent coefficients of power 2 and above vanish on an open set, so everywhere. The other two clauses of M4 stay. Only the intercept matters, not the slope.

### 3. A remark under Theorem 40 is false (minor)
- **Where:** "The sign matters ... the other root would weaken it enough to admit A_4^string (1 + c stu)". The second-model report says the same.
- **What:** that amplitude grows as z^(3 - s_12) (computed: 2.95 at s_12 = 0.05). The wrong-sign bound is z^(beta + s_12) with beta < 2. It fails for s_12 < (3 - beta)/2, and M4 is asked on the whole region. So the wrong sign does not admit it. It would only if the bound were asked at large s_12 alone.
- **Repair:** delete the remark, or use finding 2.

### 4. In four dimensions the extra clause of N2 is ill-defined and not needed (minor, improves the theorem)
- **Where:** N2, "the locus where all four lambda are parallel ... the residue there is also that of Yang-Mills vertices"; last step of the proof.
- **What:** on that locus s = t = u = 0 at once, so "the residue" is not a product of two vertices in one channel. In effect the clause says "no equal-helicity pole there", which is exactly the leftover F^3 term.
- **Repair (by hand, key step computed):** five gluons remove the term without the clause.
  - Suppose the four-gluon ambiguity is Delta_4 = c s_13 [12][34]/(<12><34>) for (++++), and zero for all other helicities, as the proof shows.
  - Take B_5(-++++), B = F^-1 A. By ordinary factorisation its only poles are [12] = 0 and [15] = 0. The poles <34> = 0 and <45> = 0 would need the single-minus Delta_4, which is zero.
  - So [12][15] B_5 has no pole in codimension one. Five-point spinor kinematics is a complete intersection whose singular set (both spinor matrices of rank at most 1) has codimension 5, so it is normal and [12][15] B_5 is regular.
  - But at [12] = 0 it must equal [15] Delta_4(P,3,4,5) A_3. This blows up like 1/eps where lambda_3, lambda_4, lambda_5, lambda_P align (computed), while [15] stays finite. So c = 0. All-minus is the mirror image.
  - The clause is still needed for a statement about four gluons alone.

### 5. Prior work is understated (moderate for novelty)
- **Boels and Hansen, arXiv:1402.6356, section 5 (read).** The file cites them for a sketch that assumes integer levels and a Yang-Mills basis. Their section 5 also proposes a *definition* of the open-string S-matrix: unitarity, locality, colour ordering, universal monodromy, string-like behaviour under BCFW shifts, and all roots on one side of all poles with a unique lightest particle. They say a self-contained proof is lacking. This is close to the hypotheses of Theorem 35, which is best presented as a proof of a sharper version of that 2014 proposal. They also suspect that the monodromy assumption could be dropped.
- **Barreiro and Medina, arXiv:1310.5942 (read in part), not cited.** They get A = F A_YM for 5 to 7 gluons from gauge invariance plus the absence of (eps.k)^N terms. They attribute that absence to supersymmetry.
- **Repair:** cite both. No paper found has the statement of 35 or 43. The nearest all-n result, arXiv:2612.00152, concerns the Koba-Nielsen integral from other axioms (abstract read).

### 6. What "two relations" really contains (minor, wording)
At four points the count holds for *any* function times the Yang-Mills amplitude, and at five points for any such 2 x 2 dressing. There the content is that the coefficients follow one rule for all labels. An average of two strings with different alpha' passes the four-point count and fails that rule (computed). The derivation of the phases uses n = 6 and, in step 2, two more legs, so n = 8. The count for all n is needed to get the relations for all n.

## The questions asked

1. **Supersymmetry and polarisations.** Not used.
   - *n = 4:* the repaired step stays at s_12 ≠ 0, where t = 0 and u = 0 do not meet. It needs no common prefactor.
   - *D ≥ 5:* the invariance argument treats all tensor structures together, so F^3, F^4, R-type and parity-odd terms need no separate treatment. The pairs (1,3) and (1,4) have no common invariant tensor in D = 5 to 10, epsilon tensors allowed (computed).
   - *D = 4:* single-minus and two-minus amplitudes die because an opposite-helicity pair has spin at least 2. All-plus is finding 4. For n ≥ 5 the orbit contains the helicity scaling of one leg (computed).
2. **Growth.** It works for each fixed set of polarisations and momenta, and no uniformity between kinematic points is needed. Within one boost the bound must hold on the ray, in the half-plane and in the strip, and M4 states all three.
   - At n = 5, z^(s_12) F converges to an invertible matrix at arg z = 0, 1.2 and 1.5, and det F matches L1 (computed).
   - Lemma C holds at n = 4, 5, 6 (computed).
   - Massive residues, multi-residues and massive factorisation are never used. That is a strength: massive poles are removed through det F.
3. **Counterexamples tried.** See the table.
4. **Theorem 43.** (R) for all n does give the relations, with its regularity clause. It is the assumption closest to the conclusion. It is best read as "monodromy with unknown phases", as the file itself admits. The phases are a real output; the collapse to two relations is not. The assumptions are not all independent as phrased: assumption 3 uses kappa, which comes from assumption 1 (finding 2 removes this). The gravity sentence is a corollary of KLT, since the kernel is assumed.

| Candidate | Excluded in 35 by | Excluded in 43 by |
|---|---|---|
| Bosonic string gluons | tachyon pole; F^3 at massless poles | same |
| Heterotic single trace | monodromy; planar poles; M4 read literally | planar poles; M4 read literally |
| (DF)^2 + YM | monodromy; tachyon; F^3 | tachyon; F^3; non-planar poles |
| Yang-Mills + F^3 alone | massless vertex | same |
| Mixture of two alpha' | monodromy | universal rule in (R) (computed) |
| Coon, non-integer spectrum | monodromy | universal rule in (R) (computed) |
| String x (1 + c sin sin sin) | growth at complex z only (computed) | same |
| String x (1 + c stu), D^2F^4-type contact terms obeying BCJ | growth: weight 3 for the structures tested (computed) | same |
| Satellites with shifted poles (Prop. 45) | monodromy | (R) at some n |
| Torus compactification, branes at rest | not a counterexample: the gluon trees are the same | not in D = 10 |

## Literature search
arXiv listings and web search on 30 December 2026: uniqueness, monodromy, minimal rank, KLT bootstrap, and the authors named in the task. Abstracts read of 2607.01790 (uniqueness of the (DF)^2 sector of the bosonic string, all n: related, not the same), 2508.09246, 2610.31197, 2610.10712, 2612.39162 and 2612.00152. The author queries for Berman, Chiang and Huang returned nothing useful, so there I rely on the earlier reviews.

## Not checked
- L1 for n ≥ 6, L2 and L3, the proof of Lemma A, and the strip estimate beyond reading it.
- Theorem 39 was read step by step; only its four-point rule was recomputed.
- Whether reflection is needed in Theorem 43.
- Full amplitudes with polarisations at n = 5 in D ≥ 5. The bosonic-string and (DF)^2 rows are by hand and from the literature.
- Findings 2 and 4 are new arguments and have had no second reading.

## Scores (10 = Nobel; 8-9 field-defining; 6-7 strong top venue; 4-5 solid; 1-3 incremental)

| | Overall | Novelty | Reason |
|---|---|---|---|
| Theorem 35 | 5 | 4.5 | Clean all-n proof without supersymmetry. But monodromy for all n is assumed, the programme dates from 2014, and the step beyond Theorem 34 is short |
| Theorem 43 | 5.5 | 5 | Phases, spectrum and amplitudes from one counting rule. But the rule is strong, and growth is assumed in unphysical kinematics |

With findings 2 and 4 built in, 43 could reach about 6.
