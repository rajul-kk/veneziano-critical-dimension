# Re-check of the repairs after attack 114

paper/main.tex, 905 lines, 30 Dec 21:05. By hand, with one short numerical check (signs of Step 5, abstract length, positivity of the H3 example).

## Result

12 of 13 findings are repaired, one partly (5). No repair broke the proof of thm:second.
One new false inference came in with the H3 example (A), one old sentence now contradicts the new theorem (B). Both are changes of one or two sentences.

## The 13 findings

| # | State | Remark |
|---|---|---|
| 1 (C) too strong | repaired | see below |
| 2 credit | repaired | accurate and fair, optional addition F |
| 3 lem:zero | repaired | nit D |
| 4 (U), legs outside T | repaired | covers m=2 and m>=3 in lem:closed; (H) is needed only with one leg outside |
| 5 rate, (H3) | partly | the intro is right; "It cannot be left out" is not shown (A) |
| 6 hermiticity | repaired | nit E |
| 7 real momenta | repaired | |
| 8 signature | repaired | correct for a leg at rest and for R |
| 9 appendix | repaired | |
| 10 abstract | repaired | 1701 characters; two omissions (C below) |
| 11 d(X) | repaired | |
| 12 one solution | repaired | |
| 13 Regge wording | repaired | |

## Attacks that failed

- **(C) for the string.** With cd>0 the sign condition holds for F_12 at z and for F'_12 at -z, or the reverse, and with the same choice at both ends z->infinity and z->0. This is why cd>0 is the right restriction. The factor s_{a+c} is constant, the bounds on 1/s_c and 1/s_a hold outside discs. Points where s_c=0 but G is regular are covered by the maximum principle.
- **(C) is enough for Step 2.** The relations for F_12 and F'_12 use G. Those for F_21 and F'_21 use Gbar, which is (C) with 1 and 2 exchanged; then (c,d) -> (-c,-d) and cd stays positive. Since b and delta are real, |Im a|=|Im c|, so one rate serves both s_a and s_c.
- **Equivalence.** (U),(E),(H),(FGgen) => (C) uses only that a+c is constant, not that delta is an integer. The converse is lem:four. Correct as now stated.
- **lem:zero, poles.** In Step 2 the moving channels are {1,X} (= {2,X'}) and {2,X} (= {1,X'}). X is good, so both families are at integers, also for non-integer delta. (delta moves only the fixed poles in b relative to a+c.) In lem:closed there are no moving poles, in prop:W all masses squared are integers by lem:four, which is proved before. Finitely many lattices of small discs have clusters of bounded size.
- **Step 5.** s_{1X'}=c-delta, s_{2X'}=a-delta, s_{a'+c'}=s_{a+c}. The third relation gives F_12=-(-1)^delta (s_c/s_{a+c}) Gbar, hence Gbar=(-1)^delta G and eq:FG. All signs correct.
- **Hermiticity sentence.** Reversed order, reversed momenta, conjugate states is the correct rule for open-string trees; closure of T under conjugation is consistent with its definition, which contains both orders.
- **Appendix.** The blow-up gives normal crossings because u_rt vanishes only on a face; the excluded face "all u=0" is the exponent Lambda. The expansion in e^{-w_0} gives only poles in {j,l}. Its coefficients fall with Lambda'.
- **H3 example.** (E) holds because the factor is symmetric. The tree goes like z^{3-P^2}, so (H1), (H2), (C) hold for P^2>3, and (H3) fails. True as a statement about four gluons.
- **Credit to 2610.27084.** Its text imposes e^{i pi alpha' s}A(s,-s-t)->0 for fixed t<=0 near zero, motivates it by KLT, and at saturation cancels the poles of the three-term combination and concludes from entireness. The paper says exactly this.

## What is left

**A. MINOR to SERIOUS (false inference introduced by the repair). "It cannot be left out", after (H3).**
The example violates (U) for every c != 0, so it does not show that (H3) is independent of the other hypotheses. Take e_1=e_4*, e_2=e_3*, transverse to the scattering plane, e_1.e_2=0. The residue at s_12=-m, normalised to 1 at x=s_23=0, is prod_{k=1..m}(1-x/k), about m^{-x}/Gamma(1-x). The deformation multiplies it by 1-c m x(m-x), which is 1 at x=0. At x=1/2 the product grows like |c| m^{3/2}. But at x=0 the final state equals the initial one, and elsewhere it is a rotated copy. So positive norm requires |residue|<=1 for 0<=x<=m (Cauchy-Schwarz).
Numerically (0<x<1) this first fails at m=12, 5, 41, 21 for c=0.1, -0.1, 0.01, -0.01.
Also nothing says that the example extends to a tower or to n>4.
The theorem does not use the sentence.

Old: `It cannot be left out: $A_4^{\str}(1+c\,s_{12}s_{23}s_{13})$ obeys \hyp{E}, and it obeys (H1), (H2) and \hyp{C} for $P^2>3$, but not (H3).`

New: `For four gluons it does not follow from the other conditions on relations and growth: $A_4^{\str}(1+c\,s_{12}s_{23}s_{13})$ obeys \hyp{E}, and it obeys (H1), (H2) and \hyp{C} for $P^2>3$, but not (H3). This example has states of negative norm at high levels, so it violates \hyp{U}, and we do not know whether (H3) follows from the other hypotheses together.`

**B. MINOR (contradiction). Open question (4)** says positivity "was not used". Theorem thm:second uses it in Step 1 of lem:four and in lem:closed.

Old: `\item Does positivity, which was not used, allow any of the other hypotheses to be dropped?`

New: `\item Does positivity, which Theorems~\ref{thm:main} and \ref{thm:unique} do not use, allow any of their hypotheses to be dropped, or (H3) in Theorem~\ref{thm:second}?`

**C. MINOR. Abstract.** "Supersymmetry and positivity are not used." can be read as true of both theorems. The second needs positive norm, no tachyons and an intercept below two for gluons, and the abstract mentions none of them. There is room for all (limit 1920).

Old: `Supersymmetry and positivity are not used. The second theorem has no counting rule. It assumes factorisation on the massive states that gluons make, falling Regge behaviour at every $n$,`

New: `This theorem uses neither supersymmetry nor positivity. The second has no counting rule. It assumes factorisation on the massive states that gluons make, with positive norms and no tachyons, falling Regge behaviour at every $n$, with intercept below two for gluons,`

**D. NIT. Discs.** The clusters in lem:zero are bounded only if the discs are small compared with the spacing of the poles. "A small fixed radius" in (H2) and (C) leaves the radius to the theory.

Old, (H2): `outside discs of a small fixed radius (in $z$ or in $1/z$) around its poles it has finite order;`

New: `outside discs of any fixed radius, however small (in $z$ or in $1/z$), around its poles it has finite order;`

In (C), old: `uniformly outside discs of a small fixed radius (in $s_{1X}$) around the poles.` New: `uniformly outside discs of any fixed radius, however small (in $s_{1X}$), around the poles.` The proof for the string gives this.

**E. NIT. Real means Lorentzian where norms are used.** The section allows real momenta of any signature, but positivity of the polarisation sums needs one time direction.

Old, (U): `Residues at real momenta respect this:` New: `Residues at real Lorentzian momenta respect this:`

Old, Step 1: `For $n\ge1$ this argument uses real momenta,` New: `For $n\ge1$ this argument uses real Lorentzian momenta,`

**F. OPTIONAL. Credit.** One clause would say where the two arguments differ. After `Step~2 of our proof of Lemma~\ref{lem:four} is the same argument, applied to two gluons and two states of the tower.` add `There saturation supplies the integer levels and the parity of the residues; here \hyp{E} and the induction along the tower do.`

No other contradiction between new and old parts found. tab:excl, the paragraph after it, "What is assumed", and the use of (H3) in part (ii) agree with each other.

## Scores

| | Score |
|---|---|
| Whole paper | 6.5/10 (after A and B; 6 with them open) |
| Novelty of thm:second | 4/10 |
| Novelty of the paper | 5/10 |

Reasons for the 4: the step to all n with a leg at rest and the passage up the tower are new and clean. But (C) is equivalent to the four-leg relations, is asked for infinitely many states, and its four-gluon case is in 2610.27084. The paper now says so honestly, which raises its quality, not its novelty.

Not checked: thm:main and thm:unique beyond the parts used here, compilation, a new literature search, the attached numerical programs.
