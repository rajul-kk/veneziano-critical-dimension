# Attack on Theorems 58, 59, 35, 57, Corollary 60 and Proposition 51

Hostile review. Hand derivations plus own code in this folder. "MP" = multiparticle/MULTIPARTICLE.md.

## Verdicts

| Target | Verdict |
|---|---|
| 1. Theorem 58 | Not broken. The proof is correct under (R) and (P) as written |
| 2. Theorem 39 in the wider setting | Not broken. (R) holds for heterotic single traces, given the known rank of Yang-Mills. (R) is not circular, but it is strong |
| 3. Theorem 59 | Logic correct. Case 3 is mostly "everything else". "Yang-Mills" in case 1 means the single traces only |
| 4. Corollary 60, Proposition 51 | The five-gluon example stands. The six-gluon failure stands for the mixture. **The claim that external gravitons already exclude it is not proved; its gh -> gh argument fails (F1)** |
| 5. Theorem 35 | True in D >= 5 with a one-line repair. In D = 4, n = 4 the last step lacks a premise (F3) |
| 6. Theorem 57, 48, 55, 56 | No error found in the proofs. The phrase "massive gluon state" is wrong (F2) |
| 7. Headlines | **"Massive states exist, so gravity is forced" is false as worded in RESULTS.md (F2).** One close paper is not cited (F5) |

## Findings

### F1. Corollary 60 "Gluons only", Proposition 51(c): gh -> gh does not exclude the mixture
**Severity:** the argument is wrong; the claim must be withdrawn or restricted. The main statement of Corollary 60 is not affected. **Sure:** high that the argument fails; high, but numerical, that gh -> gh can be repaired.

*The step.* "The coupling of h and a gluon to a state of member i is sqrt(w_i K_i/K) times that of the member. The amplitude gh -> gh then gets the gluon pole sum w_i K_i^2/K."

*Why it fails.* Five gluons fix the h-gluon coupling only of states that also couple to two gluons. Other states appear in gh -> gh: all even spins of the adjoint channel, one parity at every spin, and part of every odd spin below the top one. Their weights are free. So five gluons give a lower bound on the residue, c >= (K_i/K) b^2/a, and not the residue. (a, b, c = gg-gg, gg-gh, gh-gh.) At the forward point this forced part is 61%, 11%, 2.5%, 0.57%, 0.24% of the string's helicity-preserving residue at levels 2, 5, 10, 20, 30. It falls like 1/m^2, so it does not produce the massless pole.

*Counterexample to the argument* (`check_gh_repair.py`, `check_gh_repair_mp.py`, 4D, SU(4), lambda = 1). Keep the five-gluon couplings. Give gh -> gh the weights u_i = w_i. Then sum u_i K_i = K, so all massless poles are right. Members with K_i <= K are positive at once. For a member with rho = K_i/K > 1 add to its function 1/(stu) the term theta/((1+s)(1+t)(1+u)). It has no massless pole, finite spin and the same fall-off. With rho = 1.05, theta = 0.21 all adjoint gg, gh matrices are positive at levels 1 to 30 and 45 (80 digits). The least margin is always at the top spin, where it is (2 + theta m/(m+1) - 2 rho) in units of e_J: 0.005 at level 1, rising to 0.11. Without theta it is -0.1. An example with this rho: M_2/M_1 = sqrt 2 in mass squared, w_1 = 0.84.

*Limits.* Positivity at all levels is not proved. rho = 1.2 fails with this one term (level 2, spin 1). The channel gg -> hh with hhhh was not tested, so all four-particle amplitudes together may still exclude the mixture.

*Repair.* Say: "the mixture with every gh state scaled in the same way fails; whether external gravitons exclude the four- and five-gluon amplitudes is open." Change MP Prop. 51(c) and "Gluons only", and RESULTS.md "They fail ... also with two external gravitons". Proposition 52(b) is about sums of heterotic amplitudes and is not affected.

### F2. "Massive states" and "massive gluon state" are not "a massive pole in the single traces"
**Severity:** wording, but the RESULTS.md headline is false as written. **Sure:** high.

*Counterexample* (`check_ym_plus_photon.py`): single traces = pure Yang-Mills; double traces = c (d12 d34 + d14 d23 + d13 d24) P(s,t,u), P the four-photon function of the open superstring, c > 0.
- The orderings obey KK and BCJ. The massless poles of P cancel (s P = 1e-7 or less at s = 1e-8), so there is no graviton.
- Residues in D = 10: finitely many spins, all partial waves >= 0 at levels 1 to 12. Colour eigenvalues for SU(4): 17, 2, 0, all >= 0.
- Soft: |P| on large circles falls at t = -0.4 (0.10, 0.015, 0.002) and at t = 0 (0.30, 0.078, 0.020).
- The massive states are coloured. The value on the symmetric adjoint is 2, so there are massive states in the adjoint that couple to two gluons.

It satisfies what RESULTS.md, "Gravity forced by gluons", asks for ("the orderings obey the field-theory relations and massive states exist", softness, finite spin, positivity), has a mass gap, and has no graviton. Theorem 48 itself is not hit: it says "if the a's have any massive pole". The document already uses this P as "photon exchange", but did not draw the conclusion.

*Same slip elsewhere.*
- MP after Theorem 48: "field-theory relations with massive states, and then gravity".
- Theorem 57(b), last sentence, its title, table row and RESULTS.md: the bound proved is n sqrt(m_1), with m_1 the lowest pole of the *single traces*. Adding a P with a lower scale puts adjoint states below m_1, so "the lightest massive gluon state" does not follow. (In this example the bound happens to hold also for the lighter state, so this part is unproved, not refuted.)
- Theorem 59 case 1: "Yang-Mills theory" describes the colour-ordered amplitudes only.

*Repair.* Write "a massive pole in the single-trace amplitudes" everywhere.

### F3. Theorem 35, n = 4: supersymmetry is used in step 3, and D = 4 lacks a premise
**Severity:** gap, repairable. Theorem 43 (D = 10) needs only the first repair. **Sure:** high.

1. "Steps 1 to 4 of Theorem 34 do not use supersymmetry" is not true. Step 3 at n = 4 writes A_4 = f(s,t) A_4^SYM, which is supersymmetry. *Repair for D >= 5:* steps 4 onward need only s_12 != 0. There t = 0 and u = 0 do not meet, because s + t + u = 0. The residues at t = 0 and at u = 0 match those of Yang-Mills, so Delta is holomorphic along the boost.
2. In D = 4 the proof ends with "Delta = s_13 Y has a pole at s_12 = 0 unless c = 0", Y = c [12][34]/(<12><34>). On the usual branches of s_12 = 0 this is false. If only <12> = 0, momentum conservation makes [34] = 0 too and Delta is finite (`check_f3_n4.py`: |Delta| = 13 at s_12 = 1e-2 and at 1e-4). The only pole is where all four lambda are parallel (or all four lambda-tilde for the other helicity), so s = t = u = 0. That set has codimension 1 at n = 4, and the repaired step 3 says nothing about it, since it keeps s_12 != 0.
3. This Delta is the four-gluon F^3 amplitude with equal helicities, 2stu/(<12><23><34><41>) up to a constant. It obeys KK and BCJ (1e-15), grows like z for adjacent and z^0 for non-adjacent pairs. So it passes M1, M4 and every pole condition away from s = t = u = 0.

*Repair for D = 4:* state in N2 that at n = 4 the residue on the component "all lambda parallel" is also that of Yang-Mills vertices. It is then 0 for equal helicities, because one side would need the vertex (+++), and c = 0.

### F4. Theorem 59 is weaker than "three cases" sounds
**Severity:** wording. **Sure:** high.
Case 3 is the complement of cases 1 and 2 at kappa = 0. The content is that kappa != 0 needs no assumption on massive planarity. RESULTS.md, on Theorem 58, should also name the inputs it omits: massless poles planar, on the gluon only, Yang-Mills cubic vertex, no tachyon, real masses. The planarity of *massless* poles is assumed, not derived.

### F5. Prior work
**Severity:** citation missing; the novelty text needs a change. **Sure:** high for what is quoted; only abstract, introduction and keyword excerpts were read.
arXiv:2610.12318 (October 2026) treats 4D N = 4 Einstein-Yang-Mills with SO(N). Six-point factorisation, supersymmetry and a parity rule give *nonlinear* relations between single- and double-trace coefficients. They split into a branch without gravity that reduces to the open superstring and a branch with gravity that contains the heterotic string and infinite-spin towers. This is close to the split in Theorem 59 and bears on the "open" question after Corollary 60 (do six gluons force the tower?). It is listed in independent/lit34 but not in MULTIPARTICLE.md or RESULTS.md. arXiv:2612.39162 (seen in search results only) looks related and should be read.
arXiv:2310.10710 says that, given the monodromy relations, "we expect that the spectrum should be integer-spaced": an expectation, as MP says. We did not find Theorem 58 (planar poles from finite spin, all n) or Theorem 59 in a short search.

## Attacked and not broken

**Theorem 58**
- *Finite spin gives a Laurent polynomial.* For m > 0 the boost acts on the exchanged states in a finite-dimensional representation of SO(D-1); matrix elements are Laurent polynomials in z for every polarisation. This would fail at m = 0, which the theorem excludes.
- *Independence of exponentials.* With distinct kappa C_k and coefficients meromorphic at infinity, choose a direction where one term dominates; it must vanish. Holds for complex kappa.
- *Closing the circle and the cut.* The total sum of s_ij over j is 0, so moving the cut only gives a common phase. Arcs differ by q.p_T, T a proper run of J, not 0.
- *V f = 0.* Pairs with the first leg i contribute exactly the slot phase, the others do not depend on the slot.
- *Determinant.* Only the edges "all legs of S together" have non-zero multiplicity; reducible edges (two disjoint groups) do not enter. Each factor is 1 - e^{2 i kappa s_S}.
- *Lemma B for s_S.* S is a proper subset of I with |S| >= 2; rotating a pair changes s_S on every component for n >= 5.
- *Signs.* The condition is e^{2 i kappa m} = 1, the same for kappa and -kappa and for poles at +m or -m.
- *Numerics* (`check_thm58.py`): own solver, real momenta in signature (4,4), cut of the circle also moved, n = 4, 5, 6, Laurent degree up to 3, kappa/pi = 1, 1/1.3 and 1 + 0.08i. All 25 cases have the predicted dimension; non-planar entries below 1e-11. A non-planar or non-integer solution would have refuted the theorem. The gap is small (2e-6 to 6e-6) in three zero-dimension cases, against a cut at 1e-6; the hand proof covers these.

**Theorem 39 with non-planar massive poles.** Steps 1, 2, 3 and 6 use residues at massless planar channels at generic points; a massive pole elsewhere does not meet them. Heterotic single traces are an invertible s-dependent matrix times Yang-Mills orderings, so the insertions obey the two BCJ-type relations and no third. Their coefficients (1, Sigma_k) are regular. "Exactly two" is a strong count, but tan, tanh and similar functions are excluded by the proof, not by the assumption.

**Theorem 59.** kappa = 0 with only planar massive poles is excluded by Theorem 43. kappa cannot depend on n (Theorem 39). Tachyons and massless scalars in single traces are excluded by (P). Non-real kappa is excluded by the four-point argument, which I re-derived. Massive poles only in double traces fall in case 1 (F2).

**Corollary 60 at five gluons.** Checked by hand: gluon-massive, graviton-massive, massive-massive poles, with couplings sqrt(w_i) to two gluons, g between states of one member and sqrt(w_i K_i/K) to h and a gluon. Dilaton and B-field scale like the graviton (same multiplet). Levels of different members never coincide. Softness of the mixture holds on circles that avoid both sets of poles. At s_123 = 0 six gluons need rank one; the mixture has rank two.

**Theorem 35, rest.** Lemma C with own bi-adjoint code (`check_lemmaC.py`): power -1.000 at n = 4, 5, 6, and s_12 m keeps full rank. Rotations are Lorentz maps of momentum and polarisation, so a gauge shift goes to a gauge shift. For D - 2 >= 3 the only SO(D-2) invariant in V x V is the scalar product. In D = 4, n >= 5 the pair rotations generate SL(3) on the legs 1, 3, 4; the stabiliser of a generic point is trivial, so the orbit has dimension 8 and contains the helicity scaling of leg 1. For n >= 5 "all lambda parallel" has codimension n - 3 >= 2, so F3 is special to n = 4.

**Theorem 57 and the Martin lemma.** Re-derived: the contour sum (step 1) for non-integer delta, the factor t/m in step 2, convexity of log P_l(cosh theta), the Hoelder step, the choice of r, step 6 through Theorem 55, part (a). In the lemma, the Taylor coefficients of the modified kernel are >= 0 once levels m <= M are removed. Theorem 56: both signs of X follow from the vector v and need rank >= 2.

## Not checked
- Lemma A and the strip estimate of Theorem 34 (review34 covers them).
- Completeness of the literature. The papers above were not read in full.
- hhhh and gg -> hh for the repaired mixture of F1; positivity at all levels there.
- Finite-N trace relations in the definition of single and double traces.
- That the KLT kernel clause of Theorem 43 is complete.
- That Yang-Mills orderings have rank (n-3)! in fixed D = 10 for every n (review39 reports a proof).

## Physics criticism
- (R) for all n is where the string enters: two relations, one rule for all labels, coefficients that depend on s_ij only, no 0/0 at crossing channels. Yang-Mills, the open string and the heterotic single traces are what is left.
- (P) puts locality on the disk boundary in by hand at m = 0.
- M4 has the slope of (R) and holds at complex boosts.
- 16 supercharges and t = 0 softness carry the gravity theorems. Intercept 2 at t = 0 is a Regge assumption about gravity.

## Three most dangerous points
1. **F2**: the "gravity is forced" headline has an explicit counterexample as worded.
2. **F1**: Proposition 51(c) as used in Corollary 60 is wrong; "external gravitons exclude it" is open.
3. **F3**: Theorem 35, under the main Theorem 43, uses supersymmetry at n = 4 without saying so, and in D = 4 the F^3 amplitude slips through unless N2 is sharpened.

Scripts: check_thm58.py, check_lemmaC.py, check_f3_n4.py, check_gh_repair.py (double precision, only for the shares and small levels), check_gh_repair_mp.py RHO THETA LEVEL ..., check_ym_plus_photon.py, read_paper.py. Downloads are in papers/.
