# Hostile check of paper2/main.tex: Theorem 1.5 (d=4), Theorem 1.4 (d=8), claims

## (i) Fatal errors
None found. Theorem 1.5 follows from (A4). Theorem 1.4 follows from its hypotheses after two one-line repairs.

## (ii) Repairable gaps
d=4
1. (A4) uses "discrete with finite area" as an assumption, and an element of Gamma_S may carry a T-type duality, so discreteness of the
   projection is not automatic from discreteness of the full group. Repair: if the full duality group is a lattice in SL(2,R) x SO(6,N_V),
   its projection to SL(2,R) is a lattice, because so(6,N_V) has no simple factor of type A1 (an irreducible lattice needs simple factors of
   one complex type; for N_V=0 the other factor is compact). So this clause of (A4) follows from finite volume of the whole moduli space.
2. "Psi without zeros" is argued only for charged half-BPS particles. A neutral long multiplet that becomes massless at S_0 for all other moduli
   is not covered. Its massless limit contains extra states of spin >= 3/2, so it can be excluded by "the massless spectrum is that of
   N=4 supergravity with N_V vectors at every interior S". Say this. It is the step that makes m > 0 and "a cusp exists" true.
3. "tends to a non-zero constant" does follow, but no reason is given. Psi|sigma(S+1)/Psi|sigma(S) is holomorphic of modulus 1, so a constant e^{2 pi i n0}.
   Then f(q) = e^{-2 pi i n0 S} Psi|sigma has no zeros in 0<|q|<1, and the growth condition makes 1/f meromorphic at q=0. Add this line.
   Real n and irregular cusps cause no problem, since only |Psi| is used.
d=8
4. Lemma lem:eightlat, N=7, odd p: "c is a unit" is not enough. Z_p^7(c) and Z_p^7 differ if c is a non-square unit, and c=2 is one at p=3,5,11,13.
   Repair (item 3 of the last review, not carried over): K' equals K at the prime 2, so c is a 2-adic unit, and c in {2,1,1/2} gives c=1.
5. N_V=11: "there is X in L with lambda.X=1, and (2.1) gives lambda^2 <= 2" is stated for lambda with a W charge on its own line, but (6.3) needs it
   when only g lambda has one, g in Gamma(M). Repair: take X in U+U+E8, which lies in M. Then gX is in M, hence in L, and g lambda . gX = 1.
   Also D <= b/6 should read D <= max b'/6 over the cusps gLambda, and a norm-2 charge can lie over 2g' if b'=1/2 (then s_2 = s_E, so the bound holds).
   The final number 60 is unaffected.

## (iii) Wrong or overstated claims
1. Abstract: "In four dimensions the anomaly ALONE gives N_V+2 = 8 pi m/v ... So a weakly coupled limit always exists". Not so. Finite area, no zeros in the
   interior and linear growth are assumed. A compact Gamma_S is excluded only because Psi is assumed zero-free. Write "if the anomaly is cancelled
   by a zero-free holomorphic function of S, and the S-space has finite area".
2. "m=1 is the general case for these theories" is true only for prime level. Over the 42 classes of 1504.07260 (`four_tests.py`):
   1^4 2^2 4^4 (geometric CHL Z_4, N_V=8): m=5/2 for Gamma_0(4), 5/4 with Fricke, charge 1/2 at the cusp 1/2.
   Z_6: 4, or 2 with Fricke (1 needs all Atkin-Lehner elements). Z_8: 3, or 3/2 with Fricke. 2^12 (N_V=10): Psi = eta(2S)^12, m=3/2 for Gamma_0(2).
3. So m and the single charges are not integers in known theories. The remark treats integrality only as "an additional assumption".
   It must say that known theories violate it for other groups. This weakens the integrality input of (iii). No counterexample to (iii) itself found:
   that would need Gamma_S = SL(2,Z) in the variable S'=2S for 2^12 (m=1/2, N_V=10), where only a subgroup is known to me to be a duality.
4. m is the SUM over cusps, so it grows with the index of Gamma_S and depends on which dualities are counted: for the same Z_5 theory 4, 2 or 1 for
   Gamma_1(5), Gamma_0(5), Gamma_0(5)+. "N_V <= 24m-2" is therefore not a bound in terms of a local datum. For the CHL strings with Gamma_0(p) it says N_V <= 46.
   The invariant content is N_V+2 = 8 pi m/v only. State this next to (ii).
5. A cusp can have charge zero (1^-8 2^16, N_V=6, and all type II islands). "R^2 charge of its weakly coupled limits" is fine, but these cases should be mentioned.
6. Wrong citation: Remark 1 cites Harvey-Moore for the CHL eta products. hep-th/9610237 treats only T^6 and K3xT^2 (Delta). Cite 1504.07260 eq. (fR2CHL)
   and hep-th/0507014 (eq. 3.9) instead. 1504.07260 gives -log(T_2^{sum m(a)} |eta_g|^4), and with N_V+2 = sum m(a) that is the weight formula for all 42 classes.
7. Missing citation, important: 2611.37764 (and 2611.25020), 4d N=4 string islands with N_V=0 and an S-duality group. They CONJECTURE thresholds with weight
   k = (1/2) sum m(a). All 22 frame shapes have k=1, which is what (A4) requires at N_V=0. This is a real test of the paper's formula and should be used.
8. Discussion: "Without any W boson ... we have no bound for such theories" conflicts in tone with Theorem 1.5(ii). Section 8.1 also omits (A4) and (A8).
   Say "no bound from F^4".
9. "The ingredients of Theorem 1.5 are known": stronger wording is due. Given the weight, (i) is the valence formula and (ii) is Siegel's minimal area.

## (iv) Verified independently
- Weight. On K3: Maxwell weights give sigma/2 = 8 per vector, 4 gaugini with 2 zero modes and charge 1/2 give 4, together 12 = (1/2)*24. Gravity: 84-48-12 = 24.
  So (N_V+2)/2 per unit of p1/2. Agrees with 1303.6219 (coefficient 6(2+n_v)), Harvey-Moore (Delta for N_V=22) and all 42 CHL classes.
- SU(4) and SO(N_V) composite connections give no mixed gravitational term (traceless). A counterterm in the other scalars cannot cancel the U(1) part.
  The S-matrix counterterm of 1712.03928 is of the same R^2 type.
- Flux sign and factor: SL(2,Z) gives 24. Minimal area pi/3, equality case, Psi = const Delta^m for real m.
- Eta quotients: no zeros inside, all cusp orders >= 0, sum = weight*index/12, for 42+22 shapes. This is the valence formula, so only the weight is a test.
- (iii): 24m-2 >= 22 and <= 22, consistent with the extra d=4 clauses of (F). With Gamma_S = SL(2,Z) the images of the electric W bosons are the dyons which (F) drops by assumption.
- d=8: 15 and 30 for E8, D7 Gram matrix (even, det 17 = 1 mod 8, orthogonal to e1-e2), 228/10, 248/8, 264, 504, relation b^2 <= 1/2, 504D < 60 < 257 (`eight_tests.py`).
  By hand: case p=2 of the scale, triangularity of the coefficient sums, the new N_V=11 proof with the repair above, Lemma lem:prime, Steps 0-5.
- Repairs of attack116: false density lemma replaced correctly (index argument, needs 32/63 > 1/2), item 1, 2, 4, 5, 6, 7 done, item 3 done only for p=2.

## (v) Literature (arXiv API, INSPIRE citation lists of the five papers, sources read; 2026-12-31)
- No paper found that states N_V+2 = 8 pi m/v, N_V <= 24m-2, or existence of a cusp from the anomaly.
- Closest: hep-th/9610237 (Delta from S-duality and the anomaly), 1504.07260 (weights and Fricke for all CHL), 2611.37764 (islands), 1303.6219 (N_V+2).
- d=8: 2306.07766 excludes II_{10,2} by comparison with 2104.05724 and leaves D4+D4 and D8' open without swampland input. 2605.19002 covers N_V=2.
  No overlap found with the weight argument for N_V >= 6. Same physics from other assumptions: 2110.10157, 2104.05724, 2008.11729.
- The search covered titles and abstracts, so an unindexed remark could be missed.

## (vi) Ratings (10 Nobel/Turing ... 4-5 solid, 1-3 incremental)
| | overall | novelty |
|---|---|---|
| d=4 theorem | 3.5 | 3 |
| d=8 theorem | 5 | 4 |
| whole paper | 5 | 4.5 |

# Second round

No fatal error. The new theorem 1.5 (i)-(iv) is correct as a statement about (A4). One serious omission, which the first round also missed: item 1.

## Remaining errors
1. SERIOUS (novelty and a false remark). The R^2 charge n is the coefficient kappa of Kim-Tarazi-Vafa, 1912.06144 [KTV]: delta B = kappa tr(Theta R),
   inflow (kappa/2) p_1. Their eq:bound is r_G <= 24 kappa + 2 - d, which for d=4 is N_V <= 24 kappa - 2, the same formula as part (ii).
   They argue that kappa is an integer (the SO(2) in the Lorentz group) and that kappa = 0 or 1 (higher kappa gives a wound string with spin above 2,
   against T-duality), hence N_V <= 22. So part (iii) is their bound with their input. The paper cites KTV but never says this.
   Remark 3 "We do not know a derivation of n_c <= 1 from general principles" cannot stand.
   What is new: derivation from the U(1) anomaly instead of unitarity on a string, the exact equality (i), an average over cusps, the equality case.
2. "charge <= 1" depends on the group. A shift in Gamma_S may be accompanied by a duality of the other scalars. The theorem holds for any Gamma_S for which
   (A4) holds, but for a smaller group the periods and charges grow. `charges.py`: for all 42 CHL classes and 22 island shapes every charge is <= 1 with
   Gamma_0 at level N lambda. With Gamma_1(N lambda) they are <= 1 for lambda=1 but reach 6 for lambda>1 (6^4). For N=8 the two charges 1/2 become 1 for
   Gamma_1(8). So the condition is intrinsic only for the full duality group.
   The charge 1/2 for N=4 sits at an irregular cusp: its stabiliser is generated by minus a unipotent element, so the shift comes with charge conjugation.
   This is why it does not contradict integer kappa.
3. Sentence after (A4): the reason given does not cover N_V=0. SO(6) is compact, and a lattice can be the graph of a homomorphism from Gamma_S to SO(6) with infinite
   image. The conclusion holds because the projection along a compact factor is discrete. For N_V >= 1 (so(6,1) included) the argument is right.
4. N_V=11: one case of the last report is still missing. If b'=1/2, g(r) may lie over 2g' and not over a root of E8. Then s_2=s_E, so the bound is the same.
5. Intro: "whose zeros are the points with extra massless particles" is for d=8. In d=4 there are no zeros.

## Checked and correct
- (ii): v/2pi >= t/6 in all cases (g>=1; t>=3; t=2; t=1), strict except (0;2,3,oo). The step with 24m/t needs m>0, which is said.
- (iii), (iv), including Psi = const Delta. The equality case is up to conjugation of S.
- Subgroup sentence: with equal periods each cusp has [Gamma:Gamma'] cusps above it, so the average is unchanged. A period multiplied by h multiplies the charge by h.
- Definition of the charge: phase n_0, no zeros on 0<|q|<1, one-sided growth is enough.
- Remark 1: N_V = 22,14,10,8,6,6,4,4 for N=1..8. Charges 1, with one 1/2 (N=4) and two 1/2 (N=8). Bounds 22 or 18 (N=4), 16 (N=8). Atkin-Lehner elements act
  freely on the cusps for N=2,3,5,6,7, so the bound stays 22. DDMP, PV, and both island papers are cited for what they say, authors correct.
- Lemma lem:eightlat: scale now complete (N=7 odd p, N=9 by comparing primes).
- N_V=11: the g' argument and D <= 1/(6 sqrt 2) are right, up to item 4.
- All other first-round points were carried out. The abstract is now conditional and fair for d=4.

## Ratings
4d theorem: overall 3.5, novelty 2.5 (down from 3 because of item 1). Whole paper: overall 5, novelty 4.
