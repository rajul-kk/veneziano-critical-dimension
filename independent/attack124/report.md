# Attack on the D=4, n>=5 rigidity step (main_without_loop.tex, lines 491-495)

Verdict: **correct**. No fatal gap and none that needs a new idea; four cosmetic omissions. Confidence 96% for the step,
given \eqref{eq:inv}; about 90% including the derivation of \eqref{eq:inv} from its cited lemmas, which I read for
applicability here but did not re-prove.

## Answers

1. Yes: both pairs, all helicities, all n>=5 including n=5, finite rotations, and no little-group factors.
2. Yes: h = A^-1 m A on the right, h^-1 on M; it is all of SL(2), and the tilde SL(2) is tied to it by fixing p1+p3.
3. Yes: they generate SL(3); Delta is holomorphic on the whole orbit; momentum conservation holds throughout.
4. Yes: all identities are exact, det g = 1, g is the scaling; det K = <25>[25] is generically non-zero at n=5.
5. Yes: weight t^(-2h) for h = +-1; Delta = 0 for each helicity configuration.
6. Yes: the n=4 case uses only n=5 poles, not this argument; no circularity.

## Derived independently

**Pair rotation.** Let A=(lambda_1 lambda_3), At = the rows of tilde-lambda_1, tilde-lambda_3, P=A At, det P != 0.
Rotations are p -> m p m' with m, m' in SL(2). P is fixed iff m' = P^-1 m^-1 P. So the second SL(2) is not free: it is
tied to the first, and every m occurs. With h = A^-1 m A: mA = Ah, and At m' = A^-1 P P^-1 m^-1 P = A^-1 m^-1 A At = h^-1 At.
Hence the pair rotations are exactly L->Lg, M->g^-1 M with g in the SL(2) of legs 1,3. It is all of that SL(2).

**No little-group factor.** eps+ = mu tilde-lambda/<mu lambda> and eps- = lambda tilde-mu/[tilde-lambda tilde-mu] go under
(m,m') to the same expressions with rotated spinors and rotated reference, because det m = det m' = 1. The changed
reference is a gauge shift. So rotating momenta and polarisations is the same as evaluating the helicity amplitude at
the rotated spinors, for every helicity configuration. The kernel (m,m')=(-1,-1) is harmless as all weights are even.

**Finite rotations.** For D=4, P^perp is 3-dimensional. Each pair of null vectors (q, qt) gives a torus of SO(3,C); only z^0
occurring means invariance under the finite torus. All tori generate the connected group. Nothing is only infinitesimal.

**Pairs.** In (1,...,n) the neighbours of 1 are 2 and n. So 1,3 and 1,4 are both non-adjacent for all n>=5; for n=5 the
pair (1,4) works because 5 lies between. That 3,4 are adjacent is irrelevant: their rotation is never assumed.
The non-adjacent lemma applies in D=4: for generic q every propagator between the two legs has a non-zero coefficient of z.

**Poles.** Delta has no codimension-one poles (Section massless, both branches of s_ij=0). The spinor variety
sum lambda_i tilde-lambda_i = 0 has dimension 4n-4, is a complete intersection, and is singular only where all lambda are
parallel and all tilde-lambda are parallel, codimension 2n-5 >= 5. So it is normal and Delta extends to a
*holomorphic* function on all of it. The locus "all lambda parallel", which is a divisor and harmful at n=4, has
codimension n-3 >= 2. So the SL(3) orbit can meet no pole. Even without this, an orbit starting at a regular point is
not inside a polar set, and f(gh)=f(g) for h in either SL(2) holds on a dense open set of g.

**Generation.** (E31,E14) and (E41,E13) commutators give E34, E43; with the two sl(2)s this is sl(3). f is annihilated by
the corresponding left-invariant fields, so it is constant on the connected group. K, hence momentum conservation, is
fixed for every g in GL(3).

**Element.** v_i, w_i are signed 2x2 minors (cross products), signs cancel in pairs, so wv = det(LM) = det K exactly.
LE = L + s(Lv)w = L, EM = M, det(1+s vw) = 1+s det K. With det E = 1/t, det g = 1; Lg = L diag(t,1,1),
g^-1 M = diag(1/t,1,1) M. For n=5, K = -(p2+p5) and det K = <25>[25], generically non-zero.

**Weight.** With p=lambda tilde-lambda and the paper's use of [12][34]/(<12><34>) for positive helicity, the weight is
t^(-2h): t^-2 for h=+1, t^2 for h=-1. Any t with t^2 != 1 gives Delta=0, for each configuration separately.

**Why n>=5 is essential.** At n=4, K=-p2 and det K=0, so no such E exists. That is where the F^3 solution survives.

## Computed (check.py, 60 digits, random complex spinors, n=5 and 6, under 1 s, all pass)

- Left m = right h, tilde side h^-1, unit determinants; polarisation covariance; momentum conservation, for (1,3), (1,4).
- wv=det K, LE=L, EM=M, det E, det g=1, g = scaling of leg 1 only; det K=<25>[25] at n=5.
- Group commutators of the 1-3 and 1-4 root groups give the 3-4 root groups.
- Parke-Taylor: weights t^2 and t^-2 as claimed; not invariant under either pair rotation for any pair of negative
  legs; invariant under a common rotation of all legs (control). It is not a counterexample: the largest boost
  power, at z->infinity and z->0, is 1 for the pair (1,2) and 0 for (1,3), (1,4), as the growth lemmas say, but it has a
  simple pole (computed) on the (1,3) orbit where <12>(z)=0, so bounded at both ends does not make it constant. Delta differs precisely in being holomorphic there.
- n=4 control: Y=[12][34]/(<12><34>) is non-zero, invariant under all six pair rotations, and det K=0.

## Only read

Theorem and hypotheses, Sections 'Dividing by F' to 'Growth', the non-adjacent lemma, the n=4/n=5 F^3 exclusion. Not
re-proved: the determinant of F, growth of Yang-Mills and F, uniqueness of the n=4 form.

**n=4 logic.** The exclusion of c uses the n=5 poles of B(1-,2+,3+,4+,5+) only. It does not use lines 491-495.
Order: n=3; n=4 up to c; c=0 from n=5 poles; then n=5 with the now correct residues; then n=6, ... No circularity.

## Gaps (all cosmetic)

1. Line 493, "This is the same as multiplying it from the right by ...": only the lambda side is given. Repair: add
   "As p_1+p_3 is fixed, the matrix with rows tilde-lambda_1, tilde-lambda_3 is multiplied from the left by the inverse
   of that 2x2 matrix, and every m in SL(2) occurs, since p_1+p_3 is not null." Optionally: "In spinor variables the polarisations rotate
   along up to gauge transformations, so the helicity amplitudes are invariant without extra factors."
2. Line 493, "Delta is meromorphic on the connected group SL(3), so it is constant there": the reason is compressed.
   Repair: "Delta has no poles in codimension one and the variety of spinors is normal for every n>=5
   (its singular locus has codimension 2n-5), so Delta is regular on the orbit;
   it is invariant under right multiplication by both subgroups, hence constant."
3. Line 495: say that leg 1 is arbitrary only through the ordering, or simply "for every choice of helicities". Also
   "det K != 0" (line 491) is where n>=5 enters: "(for n=4 it vanishes)" would help the reader.
4. Line 446, "For a pair that is not adjacent only z^0 occurs": this also needs Delta in that ordering to be a Laurent
   polynomial. It is: Delta is rational in z there (relation coefficients times Laurent polynomials) and holomorphic
   on C^* by line 434 applied to that orbit. Repair: say so in half a sentence. Parke-Taylor fails exactly here.

Outside the target: line 504 (kappa=0) cites only the D>=5 rigidity section for Delta=0; it should also cite the D=4 one.

## Verdict and scores for the step alone

Correct; confidence 96% for the step given eq:inv, about 90% including it.

Overall 3/10, novelty 2/10. It is a clean, short replacement of a rank computation, valid for all n at once; the
ingredients (GL(k) action on leg indices, Cauchy-Binet, rank-one update) are standard.
