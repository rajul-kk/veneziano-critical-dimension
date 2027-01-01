# Recheck of the repaired draft (paper/main.tex, 30 Dec 2026 13:16, 517 lines)

Only the changes were checked. Nothing in `paper/` was edited.

| Item | Verdict | Smallest fix |
|---|---|---|
| S1 one-leg relations imply all (Ma-Du-Chen) | string: ok. Field theory: NOT ok as cited | add the short proof below, keep the citation |
| S2 vertex spans P^perp/P | ok | optional: say `p_y.eps_x` is kept non-zero in the last step |
| S3 (F0), change of basis, sec. 5.1 | ok | none |
| S4 average of two strings, n<=5, rank 5 at n=6 | ok | none |
| Lemma 4.4, (R), (P), (G), (P'), determinant bracket | ok | none |
| D=4, n=4 locus; orbit point and `orbit.py` | ok | none |
| Literature sentences | one incomplete | Cheung:2024uhn, see N3 |
| "What is assumed" and the idea paragraph | two sentences wrong as worded | N1, N2 |

## S1

What Ma, Du and Chen (arXiv:1109.0685) prove:

- String theory, sec. 3.1 to 3.3. The relations used are cyclicity and the relation in which one leg moves, for every labelling. This is exactly (R) with (cos, sin). The proof is a recursion in the number s of moved legs (their eq. 3.36). It divides by sines of sums of invariants, holds for all n and at generic momenta, and is complete. The citation is good here.
- Field theory, sec. 3.4. There is no proof for all n. They say the string discussion "extends" by alpha' -> 0 and carry this out for one example, n=5 with two moved legs. The limit is not automatic: the coefficients contain 1/alpha', so orders cancel, and the solution space of the limiting relations could be larger than the limit of the solution spaces.

So the sentences "In both cases all relations follow ..." (sec. 4) and "which imply all field-theory relations" (case kappa=0) rest on an argument that the source does not give. The statement itself is true. Proof:

**Lemma.** Let kappa=0. At generic momenta the space V_n of functions A of cyclic orderings that obey, for every leg k and every ordering of the others, sum_e A_e = 0 and sum_e Sigma_e A_e = 0 has dimension (n-3)!.

*Lower bound.* The solutions of all field-theory relations lie in V_n, and they have dimension (n-3)!.

*Upper bound, by induction on n.* For n=4 it is a direct computation (dimension 1). The dimension of a kernel at generic points is at most the dimension in any limit, so let one leg k go soft: p_k = eps q, s_kj = eps t_kj with t_kj = 2 q.p_j non-zero and sum_j t_kj = 0. Divide the second relation of k by eps. In the limit the other n-1 legs have generic (n-1)-point momenta, k obeys sum_e A_e = 0 and sum_e T_e A_e = 0 with T_e the partial sums of t_kj, and in the relations of a leg i other than k the two slots next to k have equal weights.

For a cyclic ordering w of the n-1 other legs let D_xy(w) be the sum of A over the positions of k met when going from x to y. By the first relation of k, D_xy + D_yz = D_xz and D_xx = 0 without ambiguity. A is the D of two neighbours, so A and D carry the same information.

1. For i different from x and y, D_xy obeys the two (n-1)-point relations of leg i. (Fix the ordering of the legs other than i and k, and add the relations of i over the positions of k between x and y.)
2. Let E_i be either of the two sums in the relations of leg i, applied to D_iy. By D_iy - D_iy' = D_y'y and step 1, E_i does not depend on y. Summation by parts turns the second relation of k into sum_x t_kx D_xy(w) = 0 for every y. Apply the sum over the insertions of i, i not y, to this. By step 1 only x = i survives, so t_ki E_i = 0 and E_i = 0.

Hence every D_xy obeys all one-leg relations at n-1 points, a space of dimension (n-4)! by induction. For fixed y there are n-2 functions D_xy, with one linear relation whose coefficients are not zero. So the dimension is at most (n-3)(n-4)! = (n-3)!. QED

*Consequence.* V_n is the solution space of all field-theory relations, so the one-leg relations imply them.

*String case, as a by-product.* Scale all momenta to zero. The relations (cos kappa Sigma, sin(kappa Sigma)/kappa) go to (1, Sigma), so the dimension at generic points is again at most (n-3)!. This gives an independent proof of the string statement and makes the paper self-contained. The argument uses momenta, not free s_ij, so Gram conditions do no harm (D >= 4).

*Numerical check.* Exact rank modulo a prime, n = 4, 5, 6, 7: the kernel has dimension 1, 2, 6, 24 at generic points and also in the soft limit used above.

This is severity "gap in a cited step", not an error in a result. In the paper the lemma takes about half a page. The sentence "We confirmed the dimension for n<=7" can stay.

## S2

With p_x.eps_y = 0 and p_y.eps_x = 1 the bracket is eps_y + (eps_x.eps_y) p_x. Varying eps_x gives p_x, then the space orthogonal to p_x and p_y. This has dimension D-3 modulo P. A vector whose product with p_x is (p_y.eps_x)(p_x.eps_y), up to sign, adds the missing direction. The induction for more legs, through s_Px = 0 and lower semicontinuity of the rank, is correct. The numerical rank is 8 in D=10.

## S3

A = C A' gives F' = F C. With F = Z m^{-1} and m = C m' this agrees with F' = Z m'^{-1}. Then B' = F'^{-1} A = C^{-1} B, that is B = C B', the rule that A^YM obeys. Section 5.1 now says this and the sentence that B is one object is justified. The Z integrals obey the field-theory relations in the second ordering: algebraic for KK, integration by parts for BCJ.

## S4

Up to n=5 a basis has at most two elements, so four or fewer insertions have rank at most two and at least two relations remain. At n=6 the five insertions have rank 5 (singular values 1.43, 1.26, 1.17, 3.6e-5, 5.9e-6, stable under refinement; with equal alpha' the last two fall to 1e-17). Table and text agree with this.

## Item 5

- Lemma 4.4: each explicit s_2j contributes a phase z/|z| that cancels the extra phase from the shifted power in the rotated integral. The bound is uniform.
- (R): |B| <= n-3 fits all three steps of the proof of the theorem on the phases. (P), (G), (P'): quantifiers are right.
- Determinant: the bracket treats the s_ij as independent variables, as it must.
- n=4, D=4: the locus where all channels vanish is correctly described.
- Orbit: the point has K with determinant 4 and s_13, s_14 non-zero. GL(3) acts transitively (orbit dimension 9-1 = 8), and all invertible K are equivalent under Lorentz transformations and scaling. `orbit.py` runs in 5 s and prints 6 without and 8 with brackets, pass.

## New faults in the new text

- **N1 (wording, false as stated).** Line 59, "The absence of tachyons turns out to remove every massive pole of B", and line 67, "There are no tachyons. This removes every massive pole". Section 5.2 uses the absence of tachyons only at positive integers s_I. All other massive poles are removed by *planarity* and the choice of basis. Fix: "Planarity and the absence of tachyons together remove every massive pole". On line 67 also drop "after the counting rule, the strongest input", or say it of the two together.
- **N2 (wording).** Line 66, "the amplitude is bounded at complex values of the boost parameter". The hypothesis is a growth bound (finite order), not boundedness. Fix: "the growth of the amplitude is also bounded at complex values".
- **N3 (literature).** Line 78, Cheung:2024uhn "from high-energy behaviour at four points". Its abstract states a second assumption: an infinite sequence in momentum transfer at which higher-spin exchanges cancel. Fix: "from high-energy behaviour and the cancellation of higher-spin exchange at a sequence of momentum transfers, at four points".
- **N4 (minor).** "The programs are available on request" is weak for a paper in which two steps are computer ranks. Attach `determinant.py`, `orbit.py` and the rank script as ancillary files.

## Scores

- Overall 6/10, at the lower end, once the kappa=0 lemma is in and N1 is fixed (5.5 as it stands). Mathematically the main theorems now hold; I found no false result.
- Novelty 4/10, unchanged. The repairs add correctness, not new content. The hypotheses (R), (P), (G) remain strong, and uniqueness from monodromy plus growth is close to existing bootstrap work.
- JHEP is realistic. PRL is not.
