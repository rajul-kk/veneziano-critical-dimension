# Attack 114: second main theorem (thm:second, sec:tower, app:tower)

Labels and line numbers refer to paper/main.tex, 904 lines, 30 Dec 20:46. Scripts here: check.py, check2.py, check3.py (seconds each).

## Summary

The proof of thm:second holds. I redid every sign and residue by hand and the four-leg relations by Gamma functions, and found no fatal error.
As written, one claim is false: the string violates (C) for some boosts the text allows (finding 1). One credit is missing: (C) for four gluons, with the pole-cancelling proof, is in 2610.27084 (finding 2). Both have repairs of a few lines.

## Verdicts

| Item | Verdict |
|---|---|
| lem:regionT | Holds, also for m=2 and massless l. Constraints solved numerically for m=2,3,4, with and without rest leg. Openness needs (P+p_l)^2 != P^2 (generic) |
| Irreducibility paragraph (575) | Holds at generic partial sums. The real open set is Zariski dense |
| lem:zero | Holds with repair (finding 3). False as literally stated |
| lem:four Step 1 | Holds, with reality of the couplings made explicit (finding 6) |
| lem:four Step 2 | Holds. All four relations in eq:FGgen checked, non-integer delta included in the argument |
| lem:four Step 3 | Holds. The a=N with N large are infinitely many distinct divisors, F_12 is regular there |
| lem:four Step 4 | Holds. K=0 at every integer b, sign (-1)^(delta+m) correct |
| lem:four Step 5 | Holds. s_{1X'}=c-delta |
| lem:closed | Holds with repair of the domain of (U) (finding 4). Both cyclic orders and both ways of making X_2 close, induction well founded |
| prop:W | Holds. n=3, n=4, W_5 table (all five kinds of channel, both ways of making Z), n>=5 |
| prop:tower, (U), (E) | Hold (standard) |
| prop:tower, (H) | Holds, at the level of rigour of a physics paper (finding 9) |
| prop:tower, (C) | Fails as stated, holds with repair (finding 1) |
| Equivalence of (C) with the relations | Holds with repair (finding 1) |
| thm:second (i), (ii) | Hold after findings 1, 3, 4 |
| sec:laurent with (H3) | Holds. lem:limitF is used on the ray only, lem:strip for the half-plane and strip, (H1) up to 3pi/4 covers both. No Phragmen-Lindelof is needed there |
| Consistency, exclusion of YM | Correct. YM fails (H1) and also (E), since alpha'>0 |
| Old against new statements | No contradiction found |

## Findings

**1. SERIOUS as stated, easy repair. The string violates (C) for some allowed boosts.** Hypothesis (C), lines 549-553; end of app:tower, line 860 on; prop:tower.
(C) is asked for every boost of legs 1,2. In D=10 the null vectors can be chosen orthogonal to P and also to p_X. Then s_1X, s_2X and s_12 do not depend on z. The text says this itself after prop:W ("for n=4 the vectors would be orthogonal to all momenta"). G then depends on z only through polarisations and has a generically non-zero constant term, so it does not fall. Four gluons already show it: take all polarisations orthogonal to the momenta with e_1.e_2 and e_3.e_4 non-zero and the other products zero. The amplitude is proportional to (e_1.e_2)(e_3.e_4), which the boost leaves unchanged. The same happens at one end if only one of c_1, d_1 vanishes. So "the open superstring obeys the hypotheses" is false as written.
Second, (H) speaks only of boosts with c_1>0 and d_1>0. For c_1 d_1<0 the claim that (U),(E),(H) and eq:FGgen imply (C) does not follow from (H) as stated.
*Repair:* in (C) write "for real momenta and boosts with s_1X = cz+...+d/z, cd>0". Step 2 uses only these.

**2. SERIOUS (credit). (C) is not a new kind of condition at four gluons, and the text does not say so.** Lines 119, 549-560.
2610.27084 imposes "forward ultrasoftness", e^{i pi alpha' s} A(s,-s-t) -> 0 at large |s| off the real axis, t near 0. That is (C) for four gluons (other range of t). Its section "Uniqueness at saturation" forms A(s,t)+e^{i pi a's}A(s,u)+e^{-i pi a't}A(t,u), cancels the poles by the parity of the residues, and concludes that an entire falling function is zero. That is Step 2.
The paper says only that the relation "was derived from its high-energy behaviour". This is also inaccurate: that paper needs the saturation of a bound on a Wilson coefficient, which supplies the spectrum and the spin parity.
*Repair:* say at (C): "for four gluons this rate is the ultrasoftness condition of [Wan:2026zss], who obtain the four-gluon relation from it at saturation of a bound; we ask it for all states of the tower." Also say that exponential suppression of non-adjacent shifts as a *consequence* of monodromy is in 1002.5029.

**3. MINOR to SERIOUS. lem:zero is false as literally stated.** Lines 577-582, (H2) line 545, introduction line 85.
"By the maximum principle the bounds hold inside the discs" needs the union of the discs to have bounded components. If poles become dense along the negative axis, discs of any fixed radius fill a strip, and (H2) says nothing inside. Counterexample to the inference: f(z) = (1/2 pi i) int_L e^{e^t}/(t-z) dt, with L around {Re t>0, |Im t|<pi}, is entire, is O(1/z) outside a half-strip and is not zero (check2.py: |z f| -> 1 outside).
All uses are safe: in lem:four and prop:W the moving poles are at integers, and in lem:closed the trees have no moving poles at all. The text does not say this.
*Repair:* add to the lemma "the moving poles lie in finitely many families s = integer + const" or "the discs can be chosen with union of bounded components", and one sentence on why it holds in each use. Require the "functions of z" to be holomorphic for z != 0. In the introduction, "a function without poles that falls in almost all directions is zero" needs "of finite order".

**4. MINOR (gap in a definition). (U) does not define the trees that lem:closed uses.** Line 535, lines 648-659.
(U) defines trees with at most one leg outside T. In lem:closed, m=2, an exchanged U orthogonal to T gives A(X_1,Z',U) A(U,g,Y) with both U and Y outside T. The same happens for m>=3. The product is dropped because the first factor is zero, but the second is not defined.
*Repair:* allow two legs outside T in (U), and say that (H) is needed for at most one.

**5. MINOR. "Without a prescribed rate" is not right for gluons.** Lines 72-85 (after thm:second) and 558.
(H3) is asked for all n and bounds the threshold by 2 in units of the alpha' of (E). That is a quantitative condition above four legs, needed for part (ii). It is not idle: A_4^str(1+c s_12 s_23 s_13) obeys (E), obeys (H1) and (C) for P^2>3 (check3.py), and fails (H3).
*Repair:* "and, apart from the bound (H3) for gluons, without a prescribed rate". Add this example to the remark after the proof or to tab:excl.

**6. MINOR. Positivity is used with a bilinear form.** Step 1 (line 610), lem:closed.
"Orthogonal ... so its norm is zero" identifies the pairing A(1,2,Y)A(Y,3,4) with a Hermitian product. This needs real three-point couplings in a real basis, A(X_1..X_n)^* = +-A(X_n..X_1) for real momenta, and T closed under conjugation. (U) says only "positive norm".
*Repair:* one clause in (U).

**7. MINOR. (H) and (C) do not say that momenta and null directions are real.** Lines 540-553. Signs of c_r and "P^2 above a threshold" have a meaning only then.
*Repair:* say it in the first sentence, with the signature left open.

**8. MINOR (undersold). The signature statement is too pessimistic.** Line 113; proof of lem:regionT.
"For n>=5, for a metric with more than one time direction" is true for boosts with a leg at rest (a null p_l orthogonal to q and q~ must vanish in Lorentzian signature) and for the region R used in (ii). Without a leg at rest the sign condition has real Lorentzian solutions with large P^2 at every n. check3.py finds them for massless legs at n=5,6,7.
*Repair:* say so. It makes (H) more physical.

**9. MINOR. app:tower is terse at three points.** Lines 836-855.
(a) That the continued product of u_rt^alpha is a distribution of finite order needs a reference (resolution of singularities or Bernstein-Sato; for string integrals 1905.10879, title and abstract only seen).
(b) For l next to j the continuation at large w_0 is done together with the rotation of all variables; say that the expansion terms are int e^{-(S+k)w_0} dw_0 on the rotated ray and only give poles in {j,l}.
(c) For general n the asymptotics of string trees in such regimes are studied in 2412.20639 (abstract: "generalized Regge", power law). Cite it beside 1002.4674 and 1002.5029.
I found no error in the rotation of the contour, the corner region, the power min(Lambda,Lambda'), the finite order, or the slot between i and j. The contour choice theta = -(pi-eps)/2 for all arg z in [0,pi-eps] works.

**10. MINOR. The abstract does not say how strong (C) is.** Lines 31-33.
The body says that (C) is equivalent, given the rest, to the relations for two gluons and two tower states. The abstract says only "a bound". A reader takes this for a weak condition.
*Repair:* add "equivalent, given the rest, to the string relations for these trees". The abstract has about 2200 characters; arXiv allows 1920, so it must be cut anyway.

**11. MINOR. d(X) has no base value.** Line 533. "The number of gluons needed to reach X" would be 1 for a gluon; prop:W uses "if it is zero". Also a general X is a linear combination of states of different origin.
*Repair:* d(gluon)=0, and "by linearity".

**12. MINOR. "This theorem has only one solution".** Line 115. One for each alpha', and only for the gluon trees. Uniqueness of the tower trees is not shown.

**13. MINOR. (H1) as "ordinary Regge behaviour".** Line 558. Uniform falloff up to the poles in all directions, at every n, for massive legs and with a leg at rest is much more than ordinary Regge behaviour at real energies.
*Repair:* "(H1) extends Regge behaviour to complex z and to all n".

## Literature

| Claim in the paper | Result |
|---|---|
| 1002.5029: non-adjacent shifts exponentially suppressed; three-leg trees determine all "at least in principle" | Correct |
| 1402.6356: could monodromy come from a non-adjacent shift; hope to drop it as input | Correct (after eq. on the BCJ limit; later "might lead to the elimination of the requirement of imposing monodromy") |
| 2610.27084: four-gluon relation from high-energy behaviour | Incomplete, finding 2 |
| 1004.3417: BCJ by induction, factorisation and large shifts | Correct. It also uses the U(1) and Kleiss-Kuijf relations and the 1/z^2 falloff of non-adjacent shifts |
| 1504.05537: delay in four-string scattering | Correct. Delays are multiples of 2 pi alpha' E, with a string of that length |

Six arXiv searches (monodromy, factorisation, Regge, open-string bootstrap, time delay) gave no earlier version of thm:second. Abstract searches are weak evidence. Closest: 1402.6356 (question), 2610.27084 (n=4 step), 1004.3417 (field-theory induction).

## Readability

- One letter, several meanings: F_12 (tree) and F (matrix); E (hypothesis, function in Step 4, energy); K (function, order of a distribution, integer shift); P (hypothesis, momentum); U (hypothesis, state); Lambda (boost, exponent); a, b, c, delta (invariants, basis labels, constants of (G)).
- A figure of the three orderings with the poles of F_12, F_21, G would replace much of the text before lem:four.
- W_5 table: say that "{Y,Z'}" means these two legs merge into V, and that leg 1 can be on either side. I first read the factor as wrong.
- Step 5: write out s_{1X'}=c-delta and s_{2X'}=a-delta instead of "up to integers and signs".
- (H) has three items, two kinds of boosts and a sign condition in one paragraph. Put the n=4 case first: c_1>0, d_1>0 is s_{jb_1} -> +infinity.
- Say early that (C) is where monodromy enters and what is gained: from two gluons and two states at n=4 to all n.

## Not checked

Theorems thm:main and thm:unique beyond what the new part uses. Integrals with real massive superstring vertex operators (I used Laurent-polynomial integrands with integer shifts, which is their general form). The n=6 falloff numerics of attack113 were not rerun. 1905.10879 and 2412.20639 were not read in full.

## Scores

- Whole paper: **6/10** now, 6.5 after findings 1 to 4.
- Novelty of thm:second: **4/10**. The step from four legs to all n with a leg at rest, and the propagation of integrality and parity up the tower, are new. But (C) is equivalent to the four-leg relations it replaces, is asked for infinitely many states, and its gluon case and proof are known.
- Novelty of the paper: **5/10**, carried by thm:unique and the counting rule.
