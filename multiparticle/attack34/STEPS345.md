# Theorem 34, steps 3, 4 and 5: attack result

**Verdict.** No counterexample was constructed: two candidates at n = 4 and one at n = 5 were tested, and there was no systematic search at n = 5, 6.
The conclusion survives, but step 4 as written has gaps, and "every ray" in M4 is unverified for the string itself at n >= 6.
Below is a repaired proof, resting on the inputs listed. It needs M4 only in a half-plane and drops the alpha' -> 0 argument, the limit of F
beyond the imaginary axis, and the separate z -> 0 condition.

| Point | Status |
|---|---|
| 3a. F invertible on massless poles | proved (lemma b: det F is a finite non-zero Gamma product there) |
| 3a'. F = F_L F_R in the basis used | not verified; bypassed |
| 3b. B has the massless poles of SYM | proved, by a shorter route that does not use F = F_L F_R |
| 3c. Delta holomorphic, general D | proved given C1, C2 |
| 3d. Delta holomorphic in 4D | proved given that the pole divisors are irreducible (assumed) and transverse (checked, n = 5, 6, 7) |
| 3e. B and Delta supersymmetric | proved |
| 4a. z^{s12} F -> M for abs(arg z) < pi/2 | proved (dominated convergence) |
| 4b. The same beyond the imaginary axis | gap in the text; true in the n = 5 tests; not needed after the repair |
| 4c. det M not identically 0 | text: limits exchanged without argument. Now proved by an explicit formula |
| 4d. Only spin < 2 in the pair (1,2) | gap in the text; proved after the repair, given C4, C5 and beta_SYM = 1. With one fermion powers +-3/2 are also allowed |
| 4e. Boost weight of legs 1, 2 (beta_SYM = 1) | heuristic argument plus checks in 4D and 10D; **not proved for all n** |
| 5a. Every multiplet of the pair has top spin >= 2 | proved, 4D and 10D |
| 5b. Delta != 0 forces the top spin to appear | proved |
| M4 for the string itself | follows from 4a and 4e in the half-plane used; for "every ray" unproved at n >= 6 |

**Cited inputs.** C1: det F or the twisted period relation at all n (as in REPORT.md). C2: the string amplitude A^str = F A^SYM factorises
correctly on massless poles. C4: disk integrals obey contiguity relations, F(s + integers) = (rational matrix) F(s). C5: SYM obeys KK and BCJ for all n.

## Step 3

1. **Massless residues (proved).** The text says B factorises because F does. A shorter argument: at s_I = 0 with all lower amplitudes equal to
   the string's (induction), Res A = sum over states of A_L A_R = Res A^str = F Res A^SYM. By lemma (b) F is finite and invertible there, so
   Res B = F^{-1} Res A = Res A^SYM. No factorised form of F, and no choice of basis, is used.
2. **Chiral branches.** In 4D s_ij = 0 is <ij> = 0 or [ij] = 0. The argument holds on each separately, provided M2 is read as "factorises on
   each branch, with both the MHV and anti-MHV A_3 of SYM". The text should say so.
3. **Massive poles in 4D.** Steps 1-2 hold at a generic point of each divisor s_I = -k. What remains is a set where two divisors meet.
   It has codimension 2 if distinct divisors share no component. `divisors4d.py`: at one random point of {s_I = -1} and of {s_I = 0} (for
   pairs, on both branches), for all channel pairs I != J, the 4 constraints, ds_I and ds_J are independent:
   n = 5, 6, 7: 270, 1560, 7315 cases, smallest singular value 0.11, 0.10, 0.067. So the Gram constraints at n = 6, 7 do no harm there.
   This is a check, not a proof: it samples one point per divisor, so it also assumes the divisors are irreducible.
4. **Removing codimension 2 (proved).** The Jacobian of sum l_i t_i = 0 is onto as soon as the l_i or the t_i span two dimensions. So the variety is
   singular only where both have rank < 2. For P^2 != 0, l_1 and l_2 are independent, so every boost orbit stays in the smooth part, and
   Hartogs' theorem on a manifold is enough. At n = 4 the 4D kinematics is special (s = 0 is also the pole of the opposite
   pair): treat it with A_4 = f(s,t) A_4^SYM directly. In 10D the Mandelstams are independent for n <= 11; beyond that the
   same transversality is needed and was not checked.
5. **Supersymmetry (proved).** The supercharges act on states and spinors, and F, m, m_s depend only on s_ij and commute with them. So B obeys the same Ward
   identities as A, and so does Delta.

## Step 4

**What is wrong or missing in the text**
- *det M.* "M tends to an invertible matrix as alpha' -> 0" exchanges z -> infinity with alpha' -> 0. The conclusion is right (see the formula).
- *Rays.* The text controls F only for one-signed c_j. For generic complex c_j the poles lie on several rays, and z^{s12}F has different
  limits in different sectors (seen at n = 5: 1.17 and 1.91). The claim should be restricted to one-signed c_j.
- *F^{-1}* must have finite order. This is not argued.
- *z -> 0* is only the exchange of the two null directions, so it is not an extra condition.

**Replacement for M4 (M4').** Take kinematics with s_2j = z c_j + v_j + w_j/z, all c_j > 0 and w_j > 0 (j = 3..n-1), and s_ij > 0 for
3 <= i < j <= n. For A(1,2,sigma,n), and with 1 and 2 exchanged, and for some a > 0:
(i) A = O(z^{beta - s12}), beta < 2, along the one ray z -> +infinity;
(ii) A = O(abs(z)^N) for some N in the half-plane Re z >= a, abs(z) large;
(iii) finite order in the strip abs(Re z) <= a.
There are no crossing poles in Re z >= a, abs(z) large. M4 with finite order implies M4' (Phragmen-Lindelof between rays), so M4' is weaker.
*Such points exist.* The construction in `susy_boost.py` gives real momenta of signature (2,2) for 200, 199, 197, 195, 196 of 200 random draws at n = 4..8
(the failures were not examined). The conditions are strict inequalities on Mandelstams (real parts), so they also hold in a complex neighbourhood, in 4D
and in 10D. If Delta = 0 there, it vanishes everywhere by the identity theorem.

**Proof**
1. *Limit of F (proved).* Frame z_1 = infinity, z_n = 0, z_2 = 1/t, z_j = x_j, with 0 < x_j < 1/t in the order sigma. The z-dependence is
   prod_{j=3}^{n-1} (1 - t x_j)^{s_2j}, the weight of t is t^{s12 - 1} dt, and the column factors s_2j/(z_2 - z_j) are polynomials in z t. Put tau = z t. For
   abs(arg z) <= pi/2 - delta the modulus of the product is at most C exp(-sin(delta) abs(tau) sum c_j x_j), up to the bounded shifts v_j, which only change
   powers of (1 - t x_j). By scaling, sum c_j x_j can be set to 1. The s_ij > 0 make the x-integral converge, so dominated convergence gives
   z^{s12} F -> M, uniformly in the sector. M contains Gamma(s12) (sum c_j x_j)^{-s12}, and this sum has no zero because all c_j > 0.
   *Also:* in all of Re z >= a, with a so large that Re s_2j > 0, the modulus of each integrand is its value at the real parts, so F is polynomially bounded there.
2. *det M (proved).* Apply Stirling to the Gamma product for det F. With N = n-3, T a non-empty subset of {3..n-1}, m_T = (|T|-1)!(N-|T|)!,
   and kappa_T = -(sum of s_ij with i in T and j in {3..n} outside T):

       det M = prod_T (sum_{j in T} c_j)^{m_T kappa_T} * prod_{|T|>1} Gamma(1+s_T)^{(|T|-2)!(n-|T|-2)!} * prod_T Gamma(1+s_{T+n})^{(|T|-1)!(n-|T|-3)!}

   times Gamma(1+s12)^{N!} for the normalisation in which F = z^{-s12} Gamma(1+s12)(M + o(1)) (`regge_n.py` keeps that Gamma inside M).
   *Exponent.* sum_T m_T kappa_T = -N! s12. The coefficient of s_ij with i, j both in {3..n-1} is
   sum_k 2 C(N-2,k-1)(k-1)!(N-k)! = 2 (N-2)! sum_k (N-k) = N!. That of s_in is sum_k C(N-1,k-1)(k-1)!(N-k)! = N!.
   So det(z^{s12}F) has a finite limit, positive when c_j > 0 and s_ij > 0. **M is always invertible in this region.**
   *Check.* det M by direct quadrature over the formula: 1 to 1e-15 (n = 4, 5), 1 - 1e-7 and 1 - 1e-8 (n = 6, still converging with the number of nodes).
3. *Right half-plane.* On the positive ray F^{-1} = O(z^{s12}), so Delta(1,2,sigma,n) = O(z^{max(beta,1)}); this uses A^SYM = O(z) (see below). In all of
   Re z >= a, F is polynomially bounded, and so is 1/det F by Stirling (valid for abs(arg z) <= pi - delta). With (ii), Delta is polynomially bounded there.
4. *Left half-plane.* Exchange 1 and 2. Then s_1j = -z c_j + ..., so F in the basis (2,1,sigma,n) is in its convergent region for Re z <= -a, and
   Delta(2,1,sigma,n) is polynomially bounded there. Delta obeys field-theory BCJ, so Delta(1,2,sigma,n) is a combination of Delta(2,1,sigma',n) with
   coefficients rational in s_ij, and is polynomially bounded too. **F is not needed deep inside the region where its integral diverges.**
5. *Strip.* The two regions never overlap, because v_j + v'_j = -(sum of s_jk over k in {3..n}) < 0, so the strip abs(Re z) < a must be crossed. There a bounded number of
   shifts (C4) reaches the convergent region, so F and F^{-1} are polynomially bounded for abs(Im z) large. With (iii) Delta has finite order in
   the strip, and Phragmen-Lindelof in a strip gives a polynomial bound. So Delta is polynomially bounded at infinity, and likewise at z -> 0
   (exchange the null directions). Delta is holomorphic for z != 0, so it is a Laurent polynomial, of degree < 2 at both ends by the positive ray.
   Powers: -1, 0, 1 for two bosons or two fermions. For one boson and one fermion Delta is a function of z^{1/2} and +-3/2, +-1/2 are allowed (use z = y^2).
6. *From powers to spin (proved).* Fix the other legs and turn the pair by g in SL(2,C) (or SO(9,C)). This gives a holomorphic function of g whose weights
   under an open set of tori, at an open set of base points, are < 2 in modulus. By analyticity this holds for every torus. A spin-j component has
   weight j for some torus, so only j < 2 (integer first Young row <= 1 in 10D) occurs.

**Weights of legs 1 and 2.** The states must co-rotate with the momenta: l_1, l_2 with SL(2) at fixed eta in 4D, polarisation vectors in 10D. Then the
helicity factors are included. *Heuristic:* in a soft background the hard line from 1 to 2 is z eta^{ab} + (antisymmetric)^{ab} + (1/z) B^{ab}, as in
Arkani-Hamed and Kaplan's argument (from memory). The co-rotated polarisations add weight 0, 1, 2, so each term is O(z). Their argument is for a linear shift and ours is a
rotation with both z and 1/z terms, so this is not a citation of the needed result. Measured exponents:

| Amplitude | Adjacent pairs | Script |
|---|---|---|
| N=4 SYM MHV, n = 4..7, all components | 1.00 | `susy_boost.py` |
| N=4 SYM NMHV, n = 6 | 1.00 | `susy_boost.py` |
| 10D Yang-Mills gluons, n = 4..8, random polarisations | 1.0 (one n = 7 value read 0.82 at z = 100..1000; at z = 1e3..1e5 it is 1.00 for 4 seeds, and n = 8 is 1.00 for all 7 pairs tested) | `boost10.py` |
| 10D Yang-Mills, pair (1,3), not adjacent | 0 | `boost10.py` |

**Is the string inside M4?** In the half-plane of M4', yes for every component: A = F A^SYM = O(z^{1-s12}), by item 1 and beta_SYM = 1.
For "every ray", `ray5.py` (n = 5, det F checked to 1e-11 or better) finds z^{s12}F of order one at abs(z) = 20, 40, 80 for five choices of (c_3, c_4):
one-signed (arg z up to 3.05), opposite signs, and complex. The two complex rows at arg z = 3.14 lie on the s_15 pole ray and do not count. So M4 looks true for the string
at n = 5. At n >= 6 with complex or mixed c_j it is neither proved nor tested. I have no evidence that it fails, and M4' avoids the question.

## Step 5

1. **Spin content (proved).** Let P^2 != 0. At fixed momenta the pair has 16 x 16 = 256 = 2^8 states, and the 16 supercharges act on them as a
   Clifford algebra whose irreducible module C has dimension 2^8. So the pair states at fixed momenta are exactly one copy of C. Letting the direction vary,
   the pair space is the sum over l of C x V_l, with V_l spin l (4D) or the harmonic of degree l on S^8 (10D). C has top spin 2 (4D), or 44 + 84 + 128 (10D). So
   each summand contains spin l + 2, or a Young first row l + 2. None is below 2.
2. **Top spin must appear (proved).** Let K be the pair states x with Delta(x, y) = 0 for all y. The Ward identity Delta(Qx, y) = +-Delta(x, Qy) makes K stable
   under the supercharges, and covariance makes it stable under rotations. So K is a sum of C x W_l with W_l inside V_l, hence 0 or V_l by irreducibility. By step 4 every
   component of spin >= 2 lies in K. Each C x V_l has a non-zero one, so W_l = V_l for all l, and Delta = 0.
3. **Test on contact terms.** Smallest weight allowed: 2.

| Term | Weight in each adjacent pair |
|---|---|
| F^4 in N=4, n = 4 | 2, 2, 2, 2 |
| t8 F^4 in 10D, pairs (1,2), (2,3), (3,4) | 2, 2, 2 |
| D^2F^4 (factor s13) | 3, 3, 3, 3 |
| n = 5: delta^8(Q) [12][23][34][45][51] | 3, 3, 3, 3, 3 |
| n = 6: delta^8(Q) prod_A([12]eta_3 + cyclic) | 2, 2, 4, 2, 2, 4 |

F^4 saturates the bound (l = 0), so beta < 2 is sharp for step 5 alone. These terms are supersymmetric but were not required to obey BCJ.
The t8 F^4 gauge invariance is automatic from its form; the Yang-Mills code passes a gauge check (2e-15) and the NMHV formula a cyclicity check.

## Attempts at a counterexample

- Given the inputs above, the repaired proof leaves no room at any n: Delta must be supersymmetric, holomorphic, BCJ-satisfying and of weight <= 1.
- n = 4: Delta = g(s,t,u) A^SYM with g symmetric. The lowest case is stu A^SYM, of weight 3. So at n = 4 even beta < 3 is enough.
- A_string (1 + c sin(pi s) sin(pi t) sin(pi u)) satisfies M1-M3 and (i). It fails only (ii), growing like exp(2 pi abs(Im z)).
  So a bound at complex z is really needed, and (ii) is the part that does the work.
- n = 5, the natural candidate: Delta = M_3 A^SYM, with zeta_3 M_3 the zeta_3 part of F. It obeys BCJ and supersymmetry and has no string poles. `zeta3.py` extracts M_3 (a cubic with
  integer coefficients, to 1e-4) and confirms cyclic symmetry of Delta. **Weight 3 in all five adjacent pairs**, so M4 excludes it.
- n = 6: no candidate beyond the contact term above. No systematic search at n = 5 or 6.

## Changes suggested to the text

1. Replace M4 by M4'. It is weaker, and the string satisfies it given beta_SYM = 1.
2. Replace the alpha' -> 0 sentence by the formula for det M.
3. Treat Re z < 0 with the basis (2,1,sigma,n) plus BCJ.
4. In step 3 use Res A = Res A^str; state both chiral branches; use smoothness at P^2 != 0; say that transversality of the divisors is checked for n <= 7 only.
5. State beta_SYM = 1 as an input: checked for all MHV components (n <= 7), NMHV at n = 6 and 10D gluons (n <= 8), not proved.
6. Replace "powers between -1 and 1" by "below 2": boson-fermion pairs allow 3/2. Step 5 is unaffected, since its top spins are integers.

## What rests on what

- *Proved here:* 3a, 3b, 3e, 4a, 4c, item 6 of step 4, 5a, 5b.
- *Checked numerically only:* transversality of divisors (n = 5-7, 4D); beta_SYM = 1; string on general rays (n = 5).
- *Assumed:* the pole divisors in 4D are irreducible.
- *Cited:* C1, C2, C4, C5. **The weakest links are beta_SYM = 1 at general n (fermions especially) and irreducibility plus transversality in 3d.**
- Not reviewed by anyone else. Scripts: `regge_n.py`, `ray5.py`, `susy_boost.py`, `divisors4d.py`, `boost10.py`, `zeta3.py`.
