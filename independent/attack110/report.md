# Hostile review of Theorem AB and its corollary (multiparticle/TWIST.md)

## Verdict

**Holds with repairs.** I found no fatal error. The induction, the cancellation of poles, the Phragmen-Lindelof step and the corollary survive once the statement is made precise. But the main input T3(c) is the monodromy relation in another form (finding 1), and the same argument at four points is already in print (finding 2).

## Findings

**1. SERIOUS (interpretation, not logic). T3(c) is equivalent to the conclusion, at every n and in one line.**
Take the string Kleiss-Kuijf formula (arXiv:0907.1425; arXiv:1002.5029 eq. 3.22), a consequence of the monodromy relations alone:

A(2,P,1,Q) = (-1)^|P| e^{i pi s_2P} x sum over shuffles sigma of P^T and Q of [a phase that depends only on s_ij with i,j >= 3] x A(2,1,sigma).

- Only s_2P depends on z, with s_2P = C_P z + ... So at z = iy its modulus is e^{-pi C_P y}, and every amplitude on the right has 1 and 2 adjacent. The other sign choice serves z = -iy.
- Hence **monodromy + T3(b) imply T3(c)**, and even a power bound in place of e^{o(y)}. Theorem AB is the converse.
- So, given T1, T2, T3(a), T3(b): *T3(c) for all tower trees is equivalent to the monodromy relations.* Checked numerically at five points for both non-adjacent slots (ratio 1 to 1e-12 up to the overall sign).
- TWIST.md says "equivalent ... wherever the string satisfies it" under Weak points. That is too weak, and it is in the wrong place. The section "Is this more basic?" and RESULTS.md must open with this.
- "One three-particle rule and inequalities" understates the input: (c) is infinitely many conditions, for all n, all slots and all massive spinning external states, with the exact rate pi C_j. The 'pi' and the C_j are the monodromy phases.
- What is honestly gained: a bound instead of an identity; T2 isolates the part at finite energy; the pole cancellation is a clean induction. "Trade" is fair. "More basic" is not established.

**2. SERIOUS (priority). The n = 4 case is published.**
Wan, Wang, Zhou, arXiv:2610.27084, section 4.3, around eq. (4.11), use the same combination S_t(s) = A(s,t) + e^{i..s}A(s,u) + e^{-i..t}A(t,u), the same parity (-1)^{N-1}, the same rate (4.2), and the same proof: *"The phase factors and the residue reflection identity cancel all finite poles of S_t(s), making it entire. The ordinary fixed-u falloff and forward ultrasoftness fix it to zero near s = 0."* They derive the parity from saturation of a bound; TWIST.md assumes it. EXCHANGE.md cites the paper for another purpose, but TWIST.md does not mention it. The induction pattern (insertion sum, factorisation, improved large-z of non-adjacent legs, zero) is the known S-matrix proof of BCJ: arXiv:1004.3417. Theorem AB is its alpha' version. Both must be cited and the novelty claim cut to "all n, massive external legs".

**3. SERIOUS (statement; easy repair). The domain of T3 is not defined.**
"An open range of s_12" does not say which other momenta, which boosts, or what happens to polarisations. Step 4 needs a bound on a non-empty *open set of momenta*, for every polarisation. The powers in (b) are Regge powers only if the polarisations of legs 1 and 2 are boosted too (as in the paper). With leg 2 massive the exponent is 1 - P^2 = 1 - s_12 + N_2, so the range has to start above s_12 = 1 + N_2.
*Repair:* "For every n >= 4 and all states there is a non-empty open set U of real (Lorentzian) momenta and boosts with c_j, d_j > 0 for 3 <= j <= n-1, such that for all polarisations, legs 1 and 2 boosted with their polarisations, ..."
The author's existence sketch is right. P must solve |P + K_perp|^2 = K^+K^- - N_n, possible for any P^2 > 0 after a transverse boost of legs 3..n-1; then p_1 = aP + bq + b'q~, with a = (1 + N_2/P^2)/2 and b b' > 0. Checked for n = 4, 5, 6 with massive legs (`region.py`).

**4. MINOR (gap in Step 3). From (a) and (c) to a polynomial needs one more sentence.**
(c) gives only log|h| <= o(y) on the imaginary axis, not a power, so Phragmen-Lindelof in a quadrant does not give a power bound directly. *Repair:* h has exponential type; its indicator is <= 0 on the four half-axes, and each opening pi/2 is less than pi, so it is <= 0 everywhere and h has type zero. Being bounded by a power on the real axis, h is then a polynomial (Phragmen-Lindelof in half-planes). Alternatively put a power bound in (c), which the string obeys.
Also say: the discs must have a fixed radius so small that no unbounded chain of them forms. This is possible: finitely many channels, each with asymptotic spacing 1/C. The phases are bounded on discs centred on the real axis, so the maximum principle applies to W, not to single A_k. "Finite order" in (a) should simply be replaced by e^{const|z|}. As written, (a) is corrected only inside the proof.

**5. MINOR. "Hence everywhere" and generic orbits.**
Say that the momentum variety with fixed masses is irreducible for n >= 4 (D >= 4), and that the real open set is dense in it. Say also that for generic members of U no two channels are on shell at the same z, and s_1B + N has only simple zeros. (At n = 4 the two z-channels have a sum that is non-integer for generic s_12.) At n = 3 in D = 4 T2 must hold on both branches. I did not write out the irreducibility proof.

**6. MINOR. T2 as a statement on parity.**
T2 fixes only the product of the three parities. The step to "all states of level N have parity -(-1)^N" also needs connectedness of the tower through gluon emission, which holds by its definition. The theorem uses only T2, so nothing breaks.

**7. MINOR. The author's five-point test is not at one kinematic point.**
twist.py sets the real parts of the planar invariants to 0.4 *separately in every ordering*. Those are different momenta for different orderings. T3 is a statement at common momenta, where the integrals do not all converge. Redone below by continuation; T3 passes.

**8. MINOR. The g example proves less than the text says.**
The rate 2 pi/3 is right: triple poles at log(x/(1-x)) = +-2 pi i/3. g has the two symmetries, and a series starting at x^2, so the four-gluon sign rule holds. But it is a function at n = 4. Factorised T2 with tower states, positivity and n > 4 are not tested, so "only T3(c) removes it" should read "of T1-T3 at four gluons, only (c)".
*The open question can be answered for this class.* Let w(x) be an insertion independent of the momenta with the S3 symmetry. For x0 in the upper half-plane let a, b, c = arg x0, arg 1/(1-x0), arg (x0-1)/x0; their sum is pi. A singularity on the orbit of x0 limits the rate to pi - max(a,b,c) <= 2 pi/3. So a rate above 2 pi/3 leaves no singularity off the real axis. The regions a > e, b > e, c > e with e < pi/3 are convex and cover the half-plane, so w extends to the sphere minus 0, 1, infinity. T1 makes it regular there, so it is constant. For this class **any rate above 2 pi/3 forces the string**, and g is the borderline case (`insertion.py`). For w that depends on the momenta I have no proof.

**9. MINOR. T3 is asked for too many objects.**
Trees with massive legs are residues of gluon trees. T3 for them would follow by Cauchy's formula if T3 for gluons held uniformly on small circles around the massive poles. That version would concern gluons only and is worth stating. I did not prove it.

## The list of attacks, point by point

1. **Step 1, T2.** With mostly plus metric p_X^2 = p_Y^2 + s_1Y gives s_1Y = N_Y - N_X. Correct. Yang-Mills vertex: N = 0, sign -1, antisymmetric. Correct. Open superstring: the twist acts as -(-1)^N on the *whole* level, since it is (-1)^(oscillator number) up to a constant, so there is one parity per level. The twist identity maps the whole three-point function, so all tensor structures carry the same sign. Gluon trees exchange only bosonic states of the GSO-projected NS sector, so fermions do not enter. This is the standard three-point monodromy, eq. (2.20) of arXiv:1402.6356 at three points.
2. **Step 2.** Correct. The block B is a cyclic interval of (2,...,n), |rest| >= 2. The |B|+1 slots are those of the smaller problem, and "before 2" and "after n" are one slot because Sum_j s_1j = -2p_1^2 = 0, also for massive j. The factor A(X, rest) is common. All phases are entire and are evaluated on the pole. If 2 is in B, the channel is constant in z and gives no pole on the orbit. The induction uses W = 0 at lower n for all complex momenta, including those of the residue. This is supplied by continuation, but it needs T3 at all lower n with massive X.
3. **Step 3.** Correct with finding 4. At z = +iy (z to infinity) the phases grow as e^{pi C_j y} and are just cancelled by (c); at -iy the terms fall as e^{-2 pi C_j y}. At z to 0 the roles of the half-axes are exchanged. For W with the other sign everything is mirrored. h inherits the bounds, because the other part of the Laurent split is O(1/z).
4. **Step 4.** Correct with finding 3. Decay along one ray at each end kills a Laurent polynomial.
5. **Does the string obey T1-T3?**
   - (c): yes, by the formula of finding 1 plus (b).
   - (b): yes for gluons, power 1 - s_12 (paper, the remark after Lemma lem:strip, on Re z >= a and the strip where all s_ij > 0).
   - (a): follows by writing each A_k through the orderings with 1 and 2 adjacent (no z-poles on the side where they converge), with ratios of sines as coefficients. These are O(e^{const|z|}) and bounded on the real line, away from zeros of the sines; spurious zeros are covered by the maximum principle.
   - This is a sketch. Massive legs and Lorentzian signs (some s_ij < 0) I checked only by the numbers below or not at all.
   - T1-T3 are consistent with one another and with (P), (G).
6. **Corollary.** Theorem 1.2 needs (P), (G) and the relations for any leg and any ordering. T1-T3 are formulated for one leg and one order, so add "and for every relabelling"; then it applies for 4 <= D <= 10. The Yang-Mills vertex comes from (P) and is needed there: T1-T3 do not fix it (an F^3 vertex has the same parity). (G) concerns small s_12 with b < 2, T3(b) large s_12 with b < 0: no conflict. (P) makes the gluon the only level-0 state in gluon trees; this is an extra input, not part of T1-T3.
7. **Circularity.** See finding 1. Bluntly: T2 says the residues of W vanish and T3(c) says that what is left vanishes. The two halves of the monodromy relation are put in separately.

## Numerical checks

`five.py`: massless five-point disk integrals at *common* momenta, continued with 3F2(1). Monodromy residual < 2e-12 in all cases (validates the code). Fit |A| = e^{-rate y} y^power at y = 4, 8, 16, both signs of y:

| real parts | order | C_j | rate/pi | power |
|---|---|---|---|---|
| s_ij > 0, s_12 = 1.26 | 12345, 21345 | 0 | 0.00, 0.00 | -1.30, -1.24 |
| | 23145 | 1.0 | 0.997 | -2.42 |
| | 23415 | 1.7 | 1.689 | -2.83 |
| s_ij > 0, s_12 = 1.69 | 12345, 21345 | 0 | 0.00, 0.00 | -1.78, -1.71 |
| | 23145 | 0.6 | 0.582 | -3.59 |
| | 23415 | 1.7 | 1.690 | -3.27 |
| s_34 < 0, s_12 = 1.71 | 12345, 21345 | 0 | 0.00, -0.01 | -1.75, -1.97 |
| | 23145 | 0.9 | 0.893 | -3.07 |
| | 23415 | 1.7 | 1.689 | -2.30 |

The adjacent power is -s_12, as expected for these integrals. The last row is from `five.py deep`: the direct 3F2 loses all digits at y = 16 (it returned a false 0.966), the shuffle formula does not; they agree at y = 4 and 8. The small deficits (0.98 instead of 1) are a finite-y effect of a three-point fit. Massive external legs and n = 6 were not tested. `twist.py` reruns as described in TWIST.md.

## Literature

Read as text extracted from arXiv unless marked.

| source | overlap | closest statement |
|---|---|---|
| Wan, Wang, Zhou 2610.27084 | **n = 4 of Theorem AB, same proof** | "The phase factors and the residue reflection identity cancel all finite poles of S_t(s), making it entire. The ordinary fixed-u falloff and forward ultrasoftness fix it to zero near s = 0." |
| Boels, Marmiroli, Obers 1002.5029, sec. 3.3 | **T3(c) for shifts at all n, derived from monodromy** | "The study of monodromy relations ... allows an elementary derivation of the non-adjacent shift behavior"; eq. (3.30) has the factor e^{2zq.(sum p_i)}, "always exponentially suppressed, regardless of the direction of z" |
| Boels, Hansen 1402.6356 | poses the question answered here; monodromy as an axiom of a target-space definition; three-point monodromy = parity of levels | "It would be interesting to see if the string monodromy relations could also be derived from a non-adjacent BCFW shift." Sec. 4: the relation "for three point amplitudes ... makes them symmetric or anti-symmetric under interchange of the two tachyon legs" |
| Feng, Huang, Jia 1004.3417 | the field-theory version: BCJ by induction on factorisation plus 1/z^2 for non-adjacent legs | "the mysterious bonus relation in gauge theory is nothing, but the BCJ-relation" |
| Chen, Du, Feng 1101.0009; Boels, Isermann 1110.4462 | general BCJ by the same method (1101.0009: search summary only) | 1110.4462: non-adjacent shifts better behaved, used to prove BCJ at tree level |
| Bjerrum-Bohr, Damgaard, Vanhove 0907.1425 | worldsheet derivation; the KK formula of finding 1 | "Identities based on monodromy for integrations in string theory are used to derive relations" |
| Stieberger 0907.2211 | worldsheet derivation, (N-3)! | contour deformation on the disc |
| Plahte 1970, Nuovo Cim. 66A, 713 | original relations, by contours | not accessible; from citing papers only |
| Chen, Elvang, Herderschee 2212.13998, 2302.04895 | monodromy at low orders from minimal rank and locality; no high energy | "string monodromy relations automatically emerge at 4-point" |
| Sheng 2609.25025 | four-point monodromy from six-point N = 4 SUSY | "the physical target supplies its own four-point monodromy" |
| Huang, Wan, Wang, Zhou 2610.02124 | same, plus dispersion | "the master equation implies the four-point splitting identity and string monodromy" |
| Chiang, Huang, Weng 2310.10710 | monodromy as input | -- |
| Dodelson, Silverstein 1504.05537 | exponential factors of non-adjacent orderings at five points | diagrams with factors exp(-i pi K_AB) are subdominant |
| Dual-model literature on twist, signature, finite energy sum rules | twist parity (-1)^N is textbook | two searches found no derivation of Plahte's relations from asymptotics; the originals are paywalled, so **absence is not established** |

I found no paper with the all-n statement for massive external states without a worldsheet. The search was limited.

## Rating

Overall **5/10**: correct after small repairs, short and clean, but the key hypothesis is the conclusion in analytic form.
Novelty **3/10**: the all-n induction with tower states is new as far as I found and answers a question of Boels and Hansen; the four-point case, the method and T3(c) are all in the literature.
