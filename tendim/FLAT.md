# Which open strings gluons can hit in four to nine dimensions: only stretched ones

Continues [TWOLEGS.md](TWOLEGS.md) (Theorem F, D = 10) and supplies hypothesis S1 of [STRETCH.md](STRETCH.md) for 4 ≤ d ≤ 9. By hand. Four reviews, three of them including d = 4; repairs included. The bracket formulas are those checked by `twolegs.py`.

**In one paragraph.** STRETCH.md assumed that every open string between the gluons scatters like a string of the ten-dimensional theory with a mass offset. Here that is derived in the way of Theorem F. The maximally supersymmetric gluon in d dimensions has k = 10 − d scalar partners. Emission of gluons and scalars from an unknown string gives eight oscillators and, from the first order in the velocity, the so(8) currents of the superstring. Nothing else can carry energy. One set of numbers stays free: the response to scalars of zero momentum, a vector q with k components. The mass formula contains q². So every open string is one of the four known towers o, v, s, c, stretched along a vector in flat k-dimensional space.

## Hypotheses

n = d − 2 ≥ 2 is the number of transverse directions, i, j = 1..n, scalars a, b = 1..k, n + k = 8. "Gluon" below means gluon or scalar partner.

- **Y1 to Y4** are X1 to X4 of TWOLEGS.md with ten-dimensional Poincaré invariance replaced by d-dimensional, for trees A(X, gluons and scalars, X') with X, X' any open strings, massive ones included. The three-point amplitudes of gluons and scalars are those of maximally supersymmetric Yang-Mills theory in d dimensions, that is, of the reduced ten-dimensional theory. Scalar labels are real. The on-shell three-point amplitude of a scalar at zero momentum is finite.
- **No twist.** Y1 holds for scalars with the same phases as for gluons. This is a real restriction: strings between a Dp-brane and a D(p+4)-brane carry gluon colour at one end, satisfy everything else, and are not of the form below. For the scalars in mixed directions the relation has cosines in place of sines.
- **Mirror.** The relation between the two edges is assumed for colour-stripped trees also when the edges lie on different stacks.

## Theorem II

*Under these hypotheses with 4 ≤ d ≤ 9, every open-string sector is a sum of copies of o, v, s, c, each with a vector q ∈ ℝ^k, and*

**α'M² = N + h − ½ + q², h = 0, ½, ½, ½.**

*Emission of gluons and scalars is that of the ten-dimensional open superstring with internal momentum q (in units of α'^{−1/2}). It does not change q or the copy. The other edge responds with −q.* So S1 holds, with m = |q|/√α' and ℓ = 2π√α'|q|.

*Proof.*
1. *Oscillators.* Step 1 of Theorem F uses only the exchange relation and the merged gluon at k₁·k₂ = 0. The masses of X, X' do not enter, because a = 2α'k·p_X. With polarisations e among all eight directions, [A_m^I, A_n^J] = mδ^{IJ}δ_{m+n}. The scalars at zero momentum give A_0^a. They commute with all A's, and also with all emissions at non-zero velocity, since a scalar at rest carries no momentum. So the A_0^a are commuting hermitian matrices on the copies. Diagonalise them and write A_0^a = √2 q^a. The other edge has −√2 q^a by the mirror rule at m = 0.
2. *First order in the velocity.* Now e has eight components and v only n. R_m(T) is defined for 8 × n labels T = e ⊗ v. The bracket of Theorem F, step 2, contains only labels of this form on its right side, so it holds unchanged where it was derived, for v, w null and orthogonal. For n ≥ 4 such pairs span everything but the contraction v·w. For n = 2, 3 they miss also the part antisymmetric in v, w. That part follows from Lorentz invariance: K(e,v) = [Λ_v, A(e)] with null rotations Λ, which commute, so in [K(v), K(w)] − [K(w), K(v)] at fixed e, f the second-order term drops out and only [Λ_v, [A, K(w)]] − (v ↔ w) remains, which is known.
3. *Gluon labels, e in the n directions.* Step 3 of Theorem F works for n × n labels if n ≥ 3, since anticommutators of symmetric traceless matrices then span all symmetric matrices. For n = 2 they give only the trace, and another argument is needed. It works for all n ≥ 2. Write S_M = M s_M, let D be the contact term, ε an antisymmetric label, 1 the unit matrix, and T' symmetric and traceless. At fixed M = m + n the n³ coefficient of [R_m(ε), R_n(T')] is proportional to s + ½D, and that of [R_m(1), R_n(T')] is D − 2s. Both brackets are between local fields, so by Dong's lemma s and D are local. Then [s_m, s_n] is a polynomial in m at fixed M and the argument of Theorem F gives S = 0. Then R_n(T') = 0, and [R_m(1), R_n(T')] = 0 gives D = 0 on traceless labels. (An earlier version put n = 0 in a bracket derived only for n ≠ 0. Affine su(2) currents show that this is not allowed.) Result for all n ≥ 2: S = 0, and R_m(w ⊗ w) = L_m for every unit vector w, with L a Virasoro algebra with c = 4, and J^{ij} the affine so(n) at level 1.
4. *Scalar labels.* Write R_m(a ⊗ v) = m X_m^{av} (it vanishes at m = 0, since a soft scalar has no velocity term). Take w ⊥ v. The known bracket gives [R_m(a ⊗ v), R_n(w ⊗ w)] = (m²/(m+n)) R_{m+n}(a ⊗ v), that is, [X_m^{av}, L_n] = m X_{m+n}^{av}. So X is a field of weight 1. The same bracket at w = v must agree, because R(w ⊗ w) does not depend on w. This fixes the contact term for one scalar and one gluon label.
5. *Two scalars.* For v ⊥ w: [X_m^{av}, X_n^{bw}] = δ^{ab}J^{vw}_{m+n}. For v = w: [X_m^{av}, X_n^{bv}] = (m − n)U^{ab}_{m+n} + C^{ab}_{m+n} + central, with U, C unknown (known terms included). The X are mutually local, so U and C are local. By the Jacobi identity with L, U has weight 0 and C weight 1. Put w ⊥ v in the Jacobi identity of X_m^{av}, X_n^{bv}, X_l^{cw}. The two double brackets on the right depend on m + n only. So the part with m − n vanishes: U commutes with X^{cw}. U does not depend on v, because v and w enter the contact term only as v·w. Taking v along each axis, U commutes with all X, hence with their brackets, hence with itself. So U_M is normal and lowers the energy for M > 0, hence nilpotent, hence zero for M ≠ 0. U_0 commutes with everything and is hermitian, so on each eigenspace it is a number u^{ab}, a correction to the level of X.
6. *so(8).* J^{ij}, X^{ai} and C^{ab} close, with [X^{av}, X^{aw}] = J^{vw}. The invariant form of so(n + k) is unique up to a factor, and it is fixed on J. So u = 0, C^{ab} = J^{ab}, and the currents form so(8) at level 1.
7. *No other energy.* L minus the Sugawara operator is a unitary Virasoro algebra with c = 0, so it is zero (step 4 of Theorem F). The products of A's in the mass-shell condition run over all eight directions, because their commutators with all A^I are fixed. The zero modes contribute ½(A_0^a)² = q²; a shift by another function of q is excluded by [L₁, L₋₁] = 2L₀.
8. *No internal spin* (from the review). Write Λ_i = Λ_i^{string}(q) + Λ'_i and S_ij = S_ij^{string} + Σ_ij.
   - Λ'_u and Σ commute with the A's. Null rotations commute, so the double commutator of M^{u−}, M^{w−} with A_m is symmetric in u, w. This reads [Λ'_u, R_m(I ⊗ w)] − [Λ'_w, R_m(I ⊗ u)] = (m/α')Σ_uw A_m^I for m ≠ 0. Take the commutator with A_{−m}^I: the left side gives zero, so **Σ = 0**. Hence [Λ'_u, R_m(I ⊗ w)] is symmetric in u and w for m ≠ 0.
   - *The same holds for the zero modes X_0^{au}.* Let p, p̄ = u ± iw, T_m = ½R_m(p ⊗ p̄), T̄_m = ½R_m(p̄ ⊗ p). Then Λ'(p) commutes with T_m, Λ'(p̄) with T̄_m, for m ≠ 0, and T_m − T̄_m = κmJ_m^{uw} with κ ≠ 0. Also [T_m, X_l^{ap̄}] = (m − l)X_{m+l}^{ap̄}, and likewise for T̄ and X^{ap}. Put Y_l = [Λ'(p), X_l^{ap̄}] and Y'_l = [Λ'(p̄), X_l^{ap}]. They agree for l ≠ 0. Let Z = Y_0 − Y'_0. Subtracting the two brackets gives [J_m, Y_l] = (2/κ)Z δ_{m+l} for m, l ≠ 0. Take the bracket with T_k for m + l + k = 0 and m, l, k ≠ 0: the left side is 0, the right side is (4k/κ)Z. So Z = 0.
   - Λ^{string} is made of products of A's, terms A_{−m}^I R_m(I ⊗ u), and q^aX_0^{au}. So in the closure of the Lorentz algebra the cross terms cancel, and [Λ'_u, Λ'_w] ∝ M²Σ_uw = 0.
   - The Λ'_u commute and are hermitian, so Λ'_u + iΛ'_w is normal. It raises the spin in the u–w plane on a mass level of finite dimension, so it is nilpotent, hence zero. ∎

## What follows

- **STRETCH.md.** S1 is replaced by the exchange relations, positivity, growth and Lorentz invariance for trees with two arbitrary legs, no twist, and the mirror rule, for 4 ≤ d ≤ 9. Equal numbers of bosons and fermions at each q still come from Theorem E or supersymmetry. S2 (nothing else at order g⁴) and S3 (discrete spectrum) stay.
- **Offsets are vectors.** In STRETCH.md only |ℓ_j| entered. Now each stretched string has a vector ℓ_j = 2π√α' q_j, which scalars of zero momentum measure.
- **Flat directions.** That the k directions are flat is not put in by hand. It comes from the k scalars and the so(8) of steps 5 and 6. But the scalars and their couplings are those of the reduced ten-dimensional Yang-Mills theory, so locally the k directions are in the input through supersymmetry. What is derived is that strings fill them as momenta with the ten-dimensional mass formula.
- **What does not fit.** Strings between branes at angles, on orbifold fixed points or in curved spaces have other spectra. Strings between Dp and D(p+2) or D(p+4), or on branes with flux, are excluded only by "no twist". Fractional branes at orbifolds lack some of the scalars.

## Weak points

- Exchange relations are assumed for all legs, as in Theorem F. In D = 10 part of this was derived in [EXCHANGE.md](EXCHANGE.md); not done here.
- The eight untwisted polarisations are an input. Derived are the fermions, the absence of anything else, and the mass formula.
- Known: in string theory such strings are stretched between parallel branes, and soft scalars move the branes. That soft scalars measure masses on the Coulomb branch is in [1105.5385](https://arxiv.org/abs/1105.5385). New at most is the uniqueness.

## Review

- First ([report](../independent/attack80/report.md), 5 ≤ d ≤ 9): correct after repairs. It found a factor √2 in A_0, a wrong reason for excluding other branes, a gap in step 5 and a false statement in step 8.
- Second ([report](../independent/attack81/report.md), d = 4): the old step 3 failed. It supplied the present step 3 and the zero-mode proof in step 8.
- Third, another internal review ([report](../independent/review73/report.md)): found the missing spin term in step 8, which shortens the proof, and confirmed the other two repairs.

- Fourth, by the other model again ([report](../independent/review74/report.md)): the rewritten steps 3, 5 and 8 hold; two sentences were made more precise.

Rating 4. The chain stays at 5.5.
