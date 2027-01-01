# Attack 123: referee report on paper/main_without_loop.tex

Line numbers refer to main_without_loop.tex. Compared with short_before_rewrite.tex by word diff.

## Verdict
No fatal error and no gap in the proofs of Theorems 1.1, 1.2, 1.3. Every changed passage in the proofs is correct. Four findings, all about wording in the abstract, the introduction and hypothesis (C). No counterexample was found.

## Findings

### 1. Wrong wording, line 96 (overclaim)
Quote: "at a given number of legs it is stronger than the condition of minimal rank used in earlier bootstraps, that the orderings span at most $(n-3)!$ dimensions"

Evidence: "stronger at a given n" says that (R) at n implies minimal rank at n. This is not proved. Section 9.2 (line 762) derives minimal rank from (R) *for all n* and the other conditions of Theorem 3.1. Its proof uses up to n+2 legs, or eight (line 259). What Proposition 9.1 (prop:rank) proves at fixed n is only that minimal rank does not imply (R).

Replacement: "and at a given number of legs it does not follow from the condition of minimal rank used in earlier bootstraps, that the orderings span at most $(n-3)!$ dimensions"

### 2. Wrong wording, line 98 (claim goes beyond its evidence; probably true, and can be supported)
Quote: "It bounds the growth at complex values of the boost parameter and not only along the real axis, which cannot be left out (Section~\ref{sec:rank})"

Evidence: Section 9 shows this for the four-gluon amplitude only (table line 752, text line 759). The theorems concern a family for all n. The deformed A_4 is not extended to n >= 5, where the massless residues must contain it. Multiplying by symmetric factors f_n does not extend it. f_5 would have to equal sin(pi s34)sin(pi s45)sin(pi s35) on s12=0 and sin(pi s14)sin(pi s45)sin(pi s15) on s23=0, and these differ on s12=s23=0.

Minimal replacement: "..., which at four gluons cannot be left out (Section~\ref{sec:rank})"

Optional stronger remark. Let zeta(3) M_3 be the cubic term of F, and A'_n = F_n exp(-eps M_3) A_n^YM with eps>0.
- By hand, for all n: at order three the monodromy relations reduce to the field-theory relations, because F has no linear term. So M_3 maps solutions of the field-theory relations to solutions, in every basis. At s_I=0 it is additive over the two factors, because F factorises order by order in the momenta. It is polynomial, so exp(-eps M_3) is entire. Hence A'_n obeys (R), (P) and reflection for ALL n and is not the string. Only (G) excludes it.
- On the real axis: for n=4, M_3 = -s12 s23 s13 ~ s12 c^2 z^2, so A' decays. For n=5, in the basis (1,2,sigma,5), M_3 = z^2 N + O(z) with
  N = [[ (s34+s35)c3^2 + s45(c3+c4)^2 , -s35 c4(2c3+c4) ], [ -s45 c3(c3+2c4) , (s34+s45)c4^2 + s35(c3+c4)^2 ]].
  This form was fitted to numerical values at three points of R, not derived. Its trace agrees with the determinant formula, and its trace and determinant are positive in all of R. So A' decays, (G1) and (G3) hold, and only (G2) fails.
- The sign of N was not checked for n>=6. A sentence in the paper should therefore say "obeys (R), (P) and reflection for all n; for n=4,5 it violates only (G2)", and should be derived properly first.

### 3. Wrong wording, line 33 (abstract understates an assumption)
Quote: "It derives them, and with them the superstring amplitudes, from conditions on trees with four legs, factorisation on massive states of positive norm, and falling Regge behaviour."

Evidence: (E) (line 526) *is* the monodromy relation of four gluons, and by lines 100 and 550 condition (C), given the rest, is equivalent to the string relations for trees with two gluons and two tower states. The abstract before the rewrite said both; now a reader can think that no string relation is put in at four legs. The introduction (line 100) is honest about it.

Replacement: "It derives them, and with them the superstring amplitudes, from the relation of four gluons, a high-energy condition on other trees with four legs, factorisation on massive states of positive norm without tachyons, and falling Regge behaviour."

### 4. Minor, line 538 against lines 82, 100, 550 (hypothesis and its description differ)
Quote: "Let $1,2$ be gluons, $X$ in $\mathcal T$ and $X'$ any state as in \hyp{U}."

Evidence: Theorem 1.3 and the introduction describe (C) as a condition on "two gluons and two states of the tower", while the hypothesis also covers X' outside the tower. The extra part is not needed. Lemma 7.5 (lem:closed) uses only (U), (H) and Lemma 7.3 (lem:zero), not Lemma 7.4 (lem:four), and gives A(1,X,2,X')=0 for X' orthogonal to T. In Steps 3 and 4 of Lemma four, X' couples to Y in T and a gluon, so its relevant part is in T.

Replacement: "Let $1,2$ be gluons and $X,X'$ in $\mathcal T$." In Lemma four Step 2 (line 606) write "for every $X'\in\mathcal T$", and at line 576 "$X,X'\in\mathcal T$". A state orthogonal to T does not couple to Y and a gluon, so \eqref{eq:good} is unaffected.

## Changed passages, one by one
| Passage | Result |
|---|---|
| Step 1, frame | Correct. In the frame where the first two r_k of B are basis vectors, the recursion runs cyclically once around ALL slots. (R3) makes u,v regular at s_1B=0 for every triple of slots, not only inside B, and (R2) covers the triples across the end of the list. So the r_k outside B are finite too and their terms have no residue. |
| Step 4 | Correct. r(x1-u x3)+r'(x2+v x3)=0. x3 is not zero, else all three vanish and there are three relations. The relabelling of 2,3,P is a relabelling of legs 2..n at n=4, so (R2) covers it, with the same function u. |
| Step 6, Pluecker | Correct, identity and signs (symbolic). The sign of det(r4,r1) uses that phi is odd. |
| kappa^2>=0, eliminating the third ordering | Correct. x_k ~ phi(s_1l) with l opposite to 1; the ordering eliminated is (2,1,3,4). |
| Lemma oneleg, (n-3)(n-4)! | Correct. n-2 functions D_xy, one linear relation with all t_x non-zero. |
| Lemma channels, K | Correct, including P_{J^c}-p_b = -(K+p_a+p_b) and the codimensions. |
| b'=max(b+s12,1) | Correct. |
| Enlarged strip | Correct. The new part a<=|Re z|<=a' is covered on the right by (G2) for (1,2,..), on the left by (G2) for (2,1,..) with relations that are rational in z. |
| Irreducibility | Correct, also for D=4 and n=4. The locus s12=0 has dimension 7 (at most) in a complete intersection of dimension 8, so it is no component. Null cones and the last quadric are irreducible for D>=4, P^2!=0; so is the cone of q in P^perp. |
| Generators span so(P^perp) | Correct. The bivectors of non-degenerate planes span all bivectors; this also covers D=5, where so(4) is not simple. |
| D=4, n=5, other channels and branches | Correct. Leg 1^- cannot sit in Delta_4. A_3(-,+,-) vanishes on <12>=0, and the other helicity of P needs Delta_4(-,+,+,+)=0. |
| Lemma four, Step 2 | Correct. h has no poles in a or c. |
| Lemma four, Step 4 | Correct. With no pole at b=-n, s_c Q=0 and s_a Qbar=0 for generic a, so Q=Qbar=0. |
| Lemma closed, other cyclic order | Correct. Channels {g,X1} and {Z',X1}; both cases V in T and V orthogonal to T close by the same induction. |
| Table before W_4 | Correct, all five channels. |
| Proposition planar, conclusion; Corollary cases | Correct. If I is not contiguous each arc holds a proper subset of I, so f=0. |
| Introduction, idea of proof, plan, bibliography order | Correct apart from findings 1 and 2. |

## Attack on the unchanged proofs
Tried without success: multiplying by symmetric factors; F times a matrix commuting with factorisation (the family of finding 2, excluded only by growth); a dependence of u,v on s_ij; phi with a sign or a pole at 0; F^3 in D=4; non-integer delta in Lemma four; states outside the tower; special loci in D=4.

## How each item was checked
- By computation: eq. (functional) and the Pluecker identity; the nine independent variables of Step 3; the signs in Lemma four Steps 4, 5 and W_4 for delta=-1,0,2,3; dim V_n=1,2,6 for n=4,5,6 with own code; orbit.py re-run (6 without, 8 with commutators); M_3 at n=5 from the disk integrals, F=1+O(s^2), and its trace against eq. (det) at large z; positivity of det N (all coefficients positive).
- By hand: every changed passage above; Steps 1-7; Lemmas region, oneleg, channels, zero, four, closed; Section 5; Proposition W; Proposition planar; Proposition nonempty; dimension counts for D=4.
- Only read: the citations and the comparison with the literature; Varchenko/Douai-Terao and Esnault et al. as quoted; Lemmas limitF and strip, Appendix A and most of Appendix B (no error seen, not re-derived line by line); the numerical claims of Section 9 (rank 5) and Appendix C; Gluon.lean was not rebuilt.

## Worth formalising next
1. Lemma oneleg in full (a, b and the induction over cyclic orderings). It is pure combinatorics, long, and Theorem 1.1 rests on it. Most valuable.
2. Lemma four, Steps 2, 4, 5 as trigonometric identities: cancellation of residues, Qbar=(-1)^delta Q at integers b, eq. (FG) from eq. (FGgen), and W_4=0. Cheap, and rich in signs.
3. Theorem phases, Steps 4 and 5: u(s,t)u(t,s)=1, exclusion of the minus sign, phi odd with phi(0)=0, and the determinants in Step 6. This joins the existing Lean pieces.
4. The rank 8 of the orbit in D=4 (a rational matrix).
5. Vf=0 in Proposition planar.

## Scores
- Overall (correctness and quality): 7/10. The proofs are sound; the hypotheses are strong and openly discussed.
- Novelty: 5/10. All-n uniqueness with unknown coefficients is new to my knowledge. The ingredients (monodromy, F, boosts, factorisation) are known, and the counting rule is close to the answer. I made no new literature search.
