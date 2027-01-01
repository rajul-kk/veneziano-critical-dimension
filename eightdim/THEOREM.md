# Eight dimensions: the anomaly weight fixes the W charges

Status (31 December 2026): proof by hand, conditional on the hypotheses. Numbers checked by `check.py`. An independent check found no fatal error; its repairs are included, and the repaired text has not been checked again. Notation and hypotheses (M), (L), (F), (W) are those of `paper2/main.tex` with d = 8, k = 2.
"Norm" means Q^2. U is the even unimodular hyperbolic plane, H = U over Z_p. N = N_V - 2.

## Statement

**(A)** There is a holomorphic modular form Psi of weight (246 + N_V)/2 on the period domain of L, for a finite-index subgroup Gamma of O^+(L), with a multiplier system of finite order.
Its divisor is the sum of the mirrors Q^perp over the pairs +-Q of W charges, each with multiplicity one.

Psi is the function whose phase cancels the composite U(1) anomaly. Origin of (A): the weight is (248 + n)/2 with n = N_V - 2 further vector multiplets (2605.19002, eq. AnomalySL2, derived there for the O(2,2) moduli with a gauge group of dimension n).
The simple zero is the one-loop effect of a massless W pair (same paper, for SU(2) enhancement). For N_V > 2 both are hypotheses here. For odd N_V use Psi^2.

**Theorem.** Assume (M), (L), (F), (W), (A), d = 8 and N_V >= 6. Fix the scale of L suitably. Then one of the following holds.

1. N_V = 18, L = II_{18,2}, and the W charges are all vectors of norm 2 (heterotic string on T^2).
2. N_V = 10, L = U+U+D8 or its odd unimodular overlattice U+U+Z^8. In both cases the W charges are all vectors of norm 2 in M = U+U+D8, and all Q in M of norm 4 with Q/2 in M* (CHL string).

**Corollary.** At every point of the moduli space, for N_V >= 6, the non-abelian gauge algebra is the one of the heterotic or of the CHL string at that point.

Without (A), the second paper leaves N_V in {9, 10, 11, 18} above 5, leaves L open for N_V = 10, and does not determine the set of W charges.

## 1. Lattices

At an allowed cusp Lambda write K = Lambda^perp/Lambda. From the second paper, for k = 2 and N >= 4: N is 7, 8, 9 or 16.
The images of the W charges are, up to scale c:

| N | images | K |
|---|---|---|
| 16 | E8+E8 or D16 | L = II_{18,2} by Theorem 1.3 |
| 9 | A1 + E8 | E8 + <b> |
| 8 | E8, or +-e_i+-e_j and +-2e_i with (p,s) = (1,0) | E8; D8 or Z^8 |
| 7 | +-e_i+-e_j, +-e_i, +-2e_i with (p,s) = (1,2) | Z^7 |

K for N = 8: 2e_i is a W charge, so x_i is an integer for x in K, and D8 < K < Z^8. For N = 7 also e_i is in K, so K = Z^7.
For N = 9: E8 is self-dual under the pairing 2x.q/q^2, so K splits.
(p,s): 2N + s + 16p = 32 and p + s <= 4.

**Lemma 1.** With the scale chosen so that the roots of E8 or the +-e_i+-e_j have norm 2, L = U + U + K with K one of: E8 + <b>; E8, D8, Z^8; Z^7.

*Proof.* Let Q be a W charge that is a root of E8, or over e_1 - e_2. Lifts of simple roots to W charges span a copy R~ in L of R = E8, D8 or D7, and pair integrally with L by the integrality condition.
So any unimodular Z_p-sublattice of R~_p splits off L_p.
Claim: Q^perp in R~_p contains H+H. For E8, R_p = H^4 and Q can be put in one summand. For D8 the same holds with R_p = H^3 + H(2) at p = 2 and H^4 at odd p.
For D7: at odd p, R_p = H^3 + <u> with Q in one H (Q and a suitable x span H; at odd p a unimodular lattice of rank 5 contains H+H). At p = 2, `check.py` lists four vectors of D7 orthogonal to e_1 - e_2 whose even Gram matrix has determinant 1 mod 8, so they span H+H.
Hence L_p = H^2 + K', where K' is the quotient at a null plane inside H+H, orthogonal to Q. By Lemma 8.1(a) of the second paper (its proof uses nothing about N, and it changes K only at p) K' is the completion of the quotient at an allowed cusp orthogonal to Q. So K' is in the table up to a scale c.

The scale is a p-adic unit. For odd p, Q has norm 2 and norm c, 2c or 4c, or for N = 9 it could be the A1 root; there L_p contains E8 and hence a unimodular Jordan component of rank >= 8, and rank K' = 9, so E8(c) must have c a unit.
For p = 2: L_2 has a unimodular Jordan component of rank >= 6 (from R~: 8, 6, 6), so K' has one of rank >= 2. Since Q in K' has norm 2, this leaves c = 1, or K' = D8(1/2) = H(1/2)^3 + H.
In the last case L_2 = H^3 + H(1/2)^3. Write L_2 = H^3 + R0 with H^3 in R~. Then Lambda is a primitive null plane of R0, R0 is 1/2-modular and even at that scale, and Lambda^perp/Lambda in R0 is 1/2-modular of rank 2. But K = H^3 + Lambda^perp/Lambda is integral, a contradiction.

So L_p = H^2 + K'_p with K' in the table for every p. Comparing two primes: K' has the same type for all p different from 2, and at p = 2 the type is that of E8, D8 or Z^8. b is fixed by the determinant.
So L is in the genus of U+U+K, and such a genus has one class. QED

The scale is determined by L (compare Jordan components), so every W charge has norm 2, or norm 4 (N = 8), or norm 1 or 4 (N = 7), or, for N = 9, norm b' or 4b', where E8 + <b'> is the quotient at an allowed cusp orthogonal to it. For N = 9 different cusps can have different b' (b'/b is a square). Norm-4 charges have Q/2 in L*.

## 2. The weight formula

Let M < L be an even sublattice M = U + U + K0 invariant under a finite-index subgroup of O(L), and Gamma(M) the discriminant kernel in SO^+(M).
Replace Gamma by a normal finite-index subgroup of Gamma(M) and let n be its index. Put Phi = product over g in Gamma(M)/Gamma of Psi|g. It is a modular form for Gamma(M) of weight n (246 + N_V)/2.
For primitive lambda in M* let delta(lambda) in [0,1] be the fraction of g for which the line of g lambda carries a W charge. The multiplicity of Phi on lambda^perp is n delta(lambda).
By Eichler's criterion delta depends only on the norm of lambda and its class in M*/M. So the divisor of Phi is a combination of special divisors.
By Bruinier's converse theorem (1210.4821, Theorem 1.2, for lattices D + U(N) + U with rank D >= 1; here N_V >= 3) Phi is a Borcherds product.
So, dividing by n, there is a weakly holomorphic form F with rational coefficients, of weight -N/2 for the dual Weil representation, with coefficients c(beta, m) (exponent -m), such that
- c(0,0) = 246 + N_V,
- for primitive lambda in M*, sum over k >= 1 of c(k lambda, k^2 lambda^2/2) = delta(lambda).

For ell in K0* and integer j put f(j, ell) = c(ell, ell^2/2 - j), the coefficient of a vector with null part of product j. Write f(-j,ell) for the vectors of norm 2j + ell^2, that is f(-j, ell) = c(ell, ell^2/2 + j).

**Lemma 2.**
(a) sum_ell f(0,ell) (ell.x)^2 = 2C x^2 with C = (1/2N) sum_ell f(0,ell) ell^2.
(b) 246 + N_V = 24 C + 24 sum_{j>=1} sigma_1(j) sum_ell f(-j,ell) - sum_{ell != 0} f(0,ell).

*Proof.* (a) Pair F with the theta series of K0 with harmonic polynomial (ell.x)^2 - ell^2 x^2/N, of weight N/2 + 2. The result is weakly holomorphic of weight 2 for SL2(Z), so its constant term is 0.
(b) Pair F with D Theta - (N/24) E2 Theta, D = q d/dq, again of weight 2. The constant term is sum_ell f(0,ell) ell^2/2 - (N/24)[ sum_ell f(0,ell) - 24 sum_{j>=1} sigma_1(j) sum_ell f(-j,ell) ] = 0, where ell = 0 contributes f(0,0) = c(0,0). Multiply by 24/N. QED

Identities of this kind are known (for example 1801.09590, 2301.12606).

**Evaluation.** Only the norms of W charges enter.

| M | orbits | right side of (b) | 246 + N_V |
|---|---|---|---|
| II_{18,2} | norm 2: delta | 264 delta | 264 |
| II_{10,2} | norm 2: delta | 504 delta | 256 |
| U+U+D8 | norm 2: delta_1; norm 1 in the vector class: delta_2 | 248 delta_1 + 8 delta_2 | 256 |
| U+U+D7 | the same two orbits | 228 delta_1 + 10 delta_2 | 255 |

For U+U+D_N: norm-2 vectors of M that carry W charges, 2N(N-1) of them in K0; C = 2(N-1) delta_1 + delta_2; the only term with j >= 1 is ell = 0, norm 2.
A W charge of norm 4 (or 1) lies on the line of a vector of norm 1 in M*, in the class of e_i. (Norm 4: Q/2 is in L* < M*, of norm 1. In D8*/D8 only the vector class has norm 1 mod 2, and in D7*/D7 the spinor classes have norm 7/4 mod 2.)

Consequences:
- **N_V = 9 is impossible**: 228 + 10 = 238 < 255.
- **N_V = 18**: delta = 1, so every norm-2 vector is a W charge. This is case 1.
- **N_V = 10, L = U+U+D8 or U+U+Z^8** (M = U+U+D8 is the even sublattice of the second): 248 delta_1 + 8 delta_2 = 256 forces delta_1 = delta_2 = 1. This is case 2. (On a line of norm 1 in M* the charge is Q = 2 lambda and not lambda, because s = 0.)

## 3. N_V = 11 is impossible

L = U+U+E8+<b>, with g the generator of <b>, g^2 = b. The W charges at the cusp are E8 roots, and g and/or 2g on the A1 line. Let s_E, s_1, s_2 be the densities of the sets of W charges over an E8 root, over g and over 2g, relative to Lambda. The lifts lie in one coset of Lambda, so all are <= 1, and s_E > 0.

*Sixth powers.* By the F^4 condition (Lemma 5.2 of the second paper, both components with the same constant): b^3 (s_1 + 64 s_2) = 15 s_E.

*Squares.* The leading Fourier-Jacobi coefficient psi(tau,z) of Psi at Lambda is non-zero, and its divisor consists of the mirrors with Q in Lambda^perp, with multiplicity one: near the boundary no other mirror occurs (Lemma 3.2(a)), and those mirrors do not depend on the variable sigma, so the divisor of Psi/e(m_0 sigma) extends to e(sigma) = 0 as a product.
For fixed tau, psi is a theta function on Hom(K, E_tau) (up to isogeny) whose multipliers under all translations come from the index, so its first Chern class is a multiple of x^2. The class of its divisor is the sum of density times (q.x)^2. Hence
b (s_1 + 4 s_2) = 30 s_E.

So 60 b s_2 = 15 s_E / b^2 - 30 s_E >= 0, that is b^2 <= 1/2, at every allowed cusp. And s_E = b (s_1 + 4 s_2)/30 <= b/6. Every W charge has norm at most max(2, 4b') <= 2 sqrt(2).

*Weight.* Take a cusp with quotient E8+<b>, n0 with n0 b an integer and n0^2 b an even integer, and M = U+U+E8+Z n0 g. Then L < M*.

Which vectors enter? Let lambda = u + a + t g in M*, with u in U+U and a in E8, be primitive with a W charge Q = k lambda on its line. If the pair (u,a) has content 1, some X in U+U+E8 has lambda.X = 1, and integrality 2 Q.X/Q^2 = 2/(k lambda^2) in Z gives lambda^2 <= 2.
- j >= 1: the norm is 2j + ell^2 <= 2 sqrt(2), so j = 1, u has content 1, and ell^2 = 0.
- j = 0, a != 0: content d >= 2 would give norm >= 8. So d = 1, a is a root and t = 0.
- j = 0, a = 0: vectors on the g line. A line contributes 2 delta >= 0 to sum f(0,ell).

Put D = delta(E8 root), which is also the coefficient for j = 1, ell = 0. Averaging s_E over g gives D <= b/6 (cusps that are not allowed contribute 0). Lemma 2(a) with x in E8 gives C = 30 D. Lemma 2(b) gives
257 <= 720 D + 24 D - 240 D = 504 D <= 84 b < 60, a contradiction.

## 4. L = II_{10,2} is impossible

Here (b) gives delta = 256/504 = 32/63. This alone is not a contradiction, not even together with closure under reflections: for a fixed root w the set {r : r^2 = 2, r.w even} is proper, closed under its own reflections, and has exactly this density (1024 of 2016 modulo 2).
What excludes it is (F): at every allowed cusp the images of the W charges are all 240 roots of E8 (section 1; the type C8 needs K = D8 or Z^8, but here K = E8). In the example a cusp orthogonal to w has only E7 + A1.
We show that a proper set W with this property, closed under reflections, has density at most 1/2.

Let W be the set of W charges, G_W the group generated by their reflections. G_W and Gamma preserve W. For null e and x orthogonal to e put
E_{e,x}(z) = z + (z.e) x - (z.x) e - (x^2/2)(z.e) e. For roots q, q + e (e null, q.e = 0) the product of the two reflections is E_{e,q} up to sign of e. E_{e,x} is additive in x.

**Step 0: W spans L.** Let M' be the span of W. It has full rank, as Gamma is Zariski dense and preserves it. The argument of Lemma 1 applies to M' in place of L: its quotients at allowed cusps contain the images of the W charges, which are all E8 roots, so they are E8. So M'_p = H^2 + E8_p for all p, M' is unimodular, and M' = L.

**Step 1: a cusp with all roots.** O^+(L) is transitive on norm-2 vectors. Fix a null plane Lambda and a root r orthogonal to it. For g random in O^+(L)/Gamma, P(g(r + lambda) in W) = delta for every lambda in Lambda. Average over lambda mod a suitable multiple of Lambda.
For fixed g the fraction of lambda with g(r + lambda) in W is 0 if g Lambda is not allowed, and otherwise 1/[g Lambda : Lambda_B], where Lambda_B is the lattice of translations at that cusp (all sets S_q are cosets of one lattice, as in Theorem 6.1 of the second paper, whose argument for one root length applies to E8). The mean is 32/63 > 1/2, so for some g the index is 1.
So there is an allowed Lambda = <e1, e2> such that every norm-2 vector in Lambda^perp is in W. Fix L = E8 + <e1,f1> + <e2,f2>. Then G_W contains E_{e,y} for e in Lambda, y in E8, and the commutator E_{e1,e2}.

**Lemma 3 (prime elimination).** Let P be a finite set of primes, r1, r2 in W, and gamma(r) in Lambda* = Z^2 the pairing of r with Lambda. There is r3 in W with gamma(r3) = gamma(r2) - k gamma(r1), such that a prime q in P divides gamma(r3) only if it divides both gamma(r1) and gamma(r2). There are infinitely many possible k.
*Proof.* Let a1, a2 be the E8 parts. For nu in Lambda, y in E8 put r2' = E_{nu,y} r2 and r3 = r2' - (r1.r2') r1 = reflection of r2'. Then gamma(r2') = gamma(r2), and with h_i = nu.r_i
k(y) = r1.r2' = k0 + y.(h2 a1 - h1 a2) - (y^2/2) h1 h2.
If q divides gamma(r1) but not gamma(r2), nothing is needed. Let q not divide gamma(r1). Then one residue of k mod q at most is forbidden, and it suffices that k(y) mod q is not constant. Choose nu with h1 prime to all such q and h1 h2 != 0 (possible if gamma(r2) != 0), so that k(y) is unbounded. If q does not divide h2, the quadratic term is not constant mod q. If q divides h2: either gamma(r2) is not proportional to gamma(r1) mod q and nothing is forbidden, or gamma(r2) = 0 mod q; then a2^2 = 2 mod 2q, so a2 is not in qE8 and the linear term is not constant. By the Chinese remainder theorem all q in P are treated at once. QED

**Step 2: some r in W has gamma(r) primitive.** Let g(r) be the content of gamma(r). If gamma(r1), gamma(r2) are independent, take P = the primes that divide det(gamma(r1), gamma(r2)). Any prime dividing gamma(r3) divides this determinant. So the primes of g(r3) are common primes of g(r1) and g(r2).
Choose r in W with gamma(r) != 0 and the fewest primes in g(r). If q divides g(r), there is r_q in W with q not dividing gamma(r_q), because W spans L and L -> Lambda* is onto. If gamma(r_q) is parallel to gamma(r), take r* in W with gamma(r*) not parallel, and replace r_q by a combination of r* and r_q with k != 0. So we may assume independence, and the combination of r and r_q has fewer primes. Contradiction.

**Step 3: all norm-2 vectors in e2^perp are in W**, after a change of basis of Lambda. Choose the basis with r.e1 = 1, r.e2 = 0. Applying E_{e1,y} and powers of E_{e1,e2} to r gives f1 + s e1, of norm 2, so e1 + f1 is in W. Let J = E8 + <e1,f1> = II_{9,1}. The simple roots of E10 (those of E8, e1 - theta, -(e1+f1)) are in W. Its Weyl group is transitive on the norm-2 vectors of J, and it fixes e2. A norm-2 vector of e2^perp is j + c e2 with j a root of J, and it is in the orbit of q + c e2 with q a root of E8, which is in W. In particular E_{e2,x} is in G_W for all x in J.

**Step 4: some r in W has r.e2 = 1.** Let v > 0 be the smallest positive value of |r.e2| on W, attained at r, and suppose v > 1. Write r = v f2 + j + s e2. As in Lemma 3, with E_{e2,x}, x in J, and P the primes of v, there is r' in W with v' = r'.e2 prime to v: for each prime q of v take r_q in W with q not dividing r_q.e2, and combine these one after the other. (The proof is the same: if q divides v then j^2 = 2 mod 2q, so j is not in qJ.) Now
k(x) = r . E_{e2,x} r' = k0 + x.w - (x^2/2) v v', w = v' j - v j'.
Claim: k(x) takes every integer value on J. Over Z_q: if q divides v (so not v') then w = v' j is non-zero mod q, the gradient w - v v' x is non-zero mod q, and Hensel's lemma applies. The case q | v' is the same with j'. If q divides neither, complete the square and use a hyperbolic plane in J_q. Over R the form is indefinite. The quadric k(x) = k in rank 10 satisfies strong approximation (homogeneous under a spin group that is not compact at the real place, with simply connected semisimple-by-unipotent stabiliser), so there is an integral solution.
Since v does not divide v', choose an integer k with 0 < |v' - k v| < v. The reflection of E_{e2,x} r' in r is in W and pairs with e2 to v' - k v. Contradiction. So v = 1.

**Step 5: W is everything.** With r.e2 = 1, applying E_{e2,x} to r gives f2 + e2 in W. Its reflection exchanges e2 and -f2, so G_W contains E_{e2,x} and E_{f2,x} for all x in J = E8 + U. These generate a group that is transitive on primitive vectors of L of given norm (Eichler; Gritsenko-Hulek-Sankaran, Prop. 3.3). So all norm-2 vectors are in W and delta = 1, but delta = 32/63. Contradiction. QED

## 5. What is not shown

- N_V <= 5. There the second paper gives nothing.
- For N_V = 10 the choice between the two charge lattices. They have the same W charges and the same gauge algebras.
- (A) for N_V > 2 is a hypothesis. It includes the absence of poles and of further zeros. The weight in it agrees with a count of the U(1) anomaly, 246 + N_V. Tests: II_{18,2} gives 132 and U+U+D8 gives 128, the weights of the known products with these divisors. (2306.07766 states weight 8 for the second; its input form has constant terms 248 and 8 at the two cusps, which gives 128.)
- The numbers 18 and 10 and the string gauge algebras were obtained before from other assumptions (2110.10157, 2104.05724).
