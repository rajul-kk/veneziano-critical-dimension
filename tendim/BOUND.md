# One W boson bounds all vector multiplets

By hand, with an exact check of the algebra: `python -B -X utf8 bound.py` (seconds). Theorem SS′ was found in a [review](../independent/attack91/report.md) of Theorem SS, rechecked here, and attacked in [attack92](../independent/attack92/report.md). TT was attacked in [attack93](../independent/attack93/report.md). A second internal review covered both ([review78](../independent/review78/report.md)). Repairs are included. Uses the F⁴ equation of [GAUSS.md](GAUSS.md) and the region of Theorem SS in [RANK.md](RANK.md).

## Theorem SS′

d dimensions, 4 ≤ d ≤ 9, k = 10 − d, flat space, 16 supercharges with gravity, and N_V vector multiplets. Assume:
- **B1.** The moduli space is Γ\SO(N_V,k)/(SO(N_V)×SO(k)), apart from the dilaton (in d = 4 apart from the SL(2) factor), and has finite volume. For N_V = k = 1 this fails, since SO(1,1) is a line. Nothing is claimed there.
- **B2.** The charges span a lattice L of rank N_V + k with an integral quadratic form, and Γ maps it to itself. In d = 4 L is the lattice of electric charges, and the W boson of B4 is electric.
- **B3.** The F⁴ coefficient is covariant under Γ, and its only singularities come from W bosons that become massless. Up to terms that do not depend on the moduli it obeys the supergravity equation of GAUSS.md. (This last part follows from supersymmetry: [EQUATION.md](EQUATION.md).)
- **B4.** At one point of the moduli space a charged vector multiplet (a W boson) is massless.

*Then N_V ≤ 26 − d.*

If N_V = 26 − d, the W bosons that survive in the region used below form the root system D16 or E8+E8 there.

Not assumed: string theory, string probes, anomalies, a closed position space, or anything about how the other vector multiplets are charged.

## Proof

If N_V ≤ k + 3 there is nothing to prove, since k + 3 < 16 + k. Let N_V ≥ k + 4.

**Step 1 (a region with many short loops).** Let Q be the charge of a W boson that is massless at the point of B4. It is massless on the whole locus Q_R = 0, the moduli space of the lattice Q^⊥, of signature (N_V − 1, k): the set where it exists is open, since moving along the locus does not break its SU(2), and closed, since a limit at finite distance keeps the massless vector. As N_V − 1 ≥ k + 3, Q^⊥ contains a null space Λ of rank k (Meyer, as in SS). By finite volume Γ has finite index in the automorphism group of L. So the region where Λ becomes short, by a factor ε, exists as in SS. There every rational direction of K = Λ^⊥/Λ has a closed small torus. K is positive definite of rank N = N_V − k. The image q of Q in K is not zero, since q² = Q² = Q_L² > 0. (In d = 9 the loci of two W bosons can cross in codimension one. The SU(2) of Q is unbroken on both sides.)

**Step 2 (which W bosons count).** A W boson with charge Q' that is massless somewhere in this region has Q'_R = 0 there. For v in Λ the integer Q'·v is of size |Q'|ε. The norms are bounded: all charges sit in representations of the SU(2) of Q', so 2(Q'·v)/Q'² is an integer for every v in L. Let Q' = mP with P primitive, P·L = cℤ and P² = ct. Then mt divides 2. So Q'² ≤ 4|det L|. (The reflection alone does not bound m.) So Q'·v = 0 and Q' lies in Λ^⊥. It acts through its image q' in K.

**Step 3 (the averaged equation).** Average F over all Wilson lines and B-fields. For x in K let F̄(x) = F̄_abcd x_a x_b x_c x_d. Then

**x² F̄(x) = Σ_q w_q (q·x)⁶, with w_q ≥ 0,** and w_q > 0 for every W boson of step 2.

- For each direction i the torus equation of PP part 1 gives ∂_i²(x²F̄ − Σ w_q (q·x)⁶) = 0. This holds for all rational i, so the polynomial of degree 6 in brackets vanishes.
- For directions in K only F̄_abcd, ΣF̄_abmm, ΣF̄_mmnn (m, n Kaluza-Klein indices) and the derivative in the volume V occur. This is a closed linear system. At the scaling 1/V of the charges the traces vanish and there is no homogeneous solution (computed in attack92 for k = 1 to 6, here for symbolic k). The full system, also without isotropy, has one homogeneous mode, V^{6/k−1}, which grows more slowly than 1/V (review78).
- Terms that do not depend on the moduli scale as V⁰ and drop out. This covers the tree term of heterotic strings, and the constants from supergravity loops in d = 4.
- The region has ε → 0 at a fixed coupling in d dimensions, where the ten-dimensional coupling can become strong. The dilaton is a separate modulus and can be taken as weak as needed for each ε.

**Step 4 (reflections).** At a point where a W boson is massless SU(2) is restored. Its Weyl group is a gauge symmetry. On L it is the reflection in the charge, so this reflection is in Γ. If the charge lies in Λ^⊥ the reflection fixes Λ and acts on K. It maps W bosons to W bosons. So the lines through the q are the root lines of a finite crystallographic reflection group W on K, and the weights are invariant under W. In the sum of step 3 only one number per W-orbit of lines matters.

**Lemma 1 (no neutral direction).** *The q span K.* Suppose x₀ is a non-zero direction orthogonal to all of them. For real y in the span of the q take x = y + t x₀ with t² x₀² = −y², t complex. Then x² = 0, so Σ w_q (q·y)⁶ = 0 for all real y, and all w_q vanish. But Q gives a positive one. ∎

**Lemma 2 (at most two components).** *If W has several irreducible components, there are two, and each has Σ w_q (q·x)⁶ = c(x²)³ with the same c.* Write P = ΣP_i(x_i) and t_i = x_i². On the cone Σt_i = 0 one can move x_1 at fixed t_1, so P_1 depends on t_1 only: P_1 = c_1t_1³, and so on. All c_i > 0. For two components c_1t_1³ + c_2t_2³ = 0 at t_2 = −t_1 gives c_1 = c_2. For three or more, t_1 + t_2 = 0 with the others zero gives equal c again, but t_1³ + t_2³ + t_3³ = 3t_1t_2t_3 on the cone, which is not zero. ∎

**Lemma 3 (one component).** Let p_n = Σx_i^n.
- *D and B, C, BC of rank N ≥ 3* (rank 2 is within the bound anyway)*.* Weight A on the lines e_i and B on e_i ± e_j give P = [A + (2N − 32)B]p₆ + 30B p₄p₂. As p₆ is not divisible by p₂, **A = (32 − 2N)B.** B = 0 would give A = 0. So B > 0, and A ≥ 0 gives N ≤ 16.
- *A of rank at least 2.* With p₁ = 0, P = (N + 1)p₆ − 10p₃² + 15p₄p₂. This is not divisible by p₂.
- *E6 and E7* fail (computed). *E8, F4, G2* and A1 have rank at most 8. ∎

**Lemma 4 (two components).** By Lemma 2 each must give (x²)³. For D, B, C, BC of rank N ≥ 3, (x²)³ contains p₂³, which P does not. So only components of rank at most 8 remain, and N ≤ 16. ∎

So N_V = N + k ≤ 16 + k = 26 − d. For N = 16 the possibilities are N = 16 in Lemma 3, where A = 0 and the system is D16, and E8+E8. ∎

## Theorem TT (the charge condition of orientifolds)

*In the region of SS′, let the root system be B, C, BC or D of rank N ≥ 3. Let Λ_B be the lattice of null shifts of the charges ±e_i ± e_j. Then the charges 2e_i occur for p of the 2^k classes of Λ_B/2Λ_B, the charges e_i for s of the 2^k classes of ½Λ_B/Λ_B, and*

**2N + s + 2^{6−k} p = 32, with p, s ≥ 0 and p + s ≤ 2^k.**

*This is the cancellation of the total charge for N movable branes on T^k/ℤ₂, with p planes of type O⁺ among the 2^k fixed points and s single half branes at different ones of the others. If the root system contains F4 or G2, then d ≤ 7.*

*Proof.* By the SU(2) of a W boson with charge R, 2(Q,R)/R² is an integer for every charge Q. So the images of W charges in K form a root system in the usual sense. Two roots at 60° have equal length, so only on the lines e_i can a root and its double both occur, and the charges are e_i ± e_j, e_i, 2e_i. Over a root q the W bosons that are massless somewhere have charges q̂ + n, with q̂ a fixed lift and n in Λ. Let S_q be the set of these n. The reflection in one W charge maps the others to W charges. Γ contains multiples of all shifts s∧v with v in Λ (SS), so S_q is invariant under a sublattice of rank k, and densities are finite and positive.
1. *e_i ± e_j.* If (q, q') = −q²/2 for two of these, the reflection gives S_q + S_q' ⊂ S_{q+q'}. Choose lifts with 0 in S_q for the simple roots of D_N. That is a choice of the Wilson lines of the origin. Then all S_q are equal, closed under addition and sign, so a lattice Λ_B.
2. *2e_i, with set P.* The reflection of 2e_2 + m in e_1 − e_2 + n is 2e_1 + m + 2n. So P + 2Λ_B ⊂ P. The reflection of e_1 − e_2 + n in 2e_2 + m is e_1 + e_2 + n + m. So P ⊂ Λ_B. Hence P consists of p classes of Λ_B/2Λ_B, and its density is p/2^k in units of Λ_B.
3. *e_i, with set T.* In the same way T + Λ_B ⊂ T and 2T ⊂ Λ_B. So T consists of s classes of ½Λ_B/Λ_B, with density s. Doubling maps these to s classes of Λ_B/2Λ_B. They are disjoint from P: otherwise Q and 2Q would be W charges that are massless together, and no gauge algebra has a root and its double. So p + s ≤ 2^k.
4. The weight of a line is the density times the sixth power of the charge. In Lemma 3, B = 1 and A = s + 64p/2^k. So A = 32 − 2N is the formula.
5. *F4 and G2.* The short roots have a lattice Λ_s of shifts, by step 1. The long roots, r = 2 or 3 times longer in norm, have cosets of one group Λ_l with rΛ_s ⊂ Λ_l ⊂ Λ_s (steps 1 and 2, and the case-by-case check in review78). So their density is r^{−j} with 0 ≤ j ≤ k. Step 3 of SS′ needs 1/8 for F4 and 1/27 for G2, so j = 3 and k ≥ 3. ∎

*Examples (lattices quoted in the review):*

| Theory | System | p, s | Needs | Known in |
|---|---|---|---|---|
| Heterotic SO(32) | D16 | 0, 0 | | d ≤ 9 |
| No vector structure, CHL ℤ₂ | C8 | 2^k/4, 0 | k ≥ 2 | d ≤ 8 |
| CHL ℤ₂ | B8 | 0, 16 | 2^k ≥ 16, so k ≥ 4 | d ≤ 6 |
| CHL ℤ₂ | F4+F4 | | k ≥ 3 | d ≤ 7 |
| ℤ₃ triple | G2+G2 | | k ≥ 3 | d ≤ 7 |

In each case the largest dimension in which the system is known equals the one allowed by TT. Not every solution of the formula is a known theory. One O⁺ plane for k = 3 gives N = 12, and s = 2 for k = 1 gives N = 15. Neither is known. The second is excluded by WW, the first is not.

## Which numbers are left

TT and SS′ leave only a few values of N_V in d = 8 and 9. This is Theorem WW in [RANKS.md](RANKS.md).

## What reflections do

Without step 4 the statement is false. The 196560 shortest vectors of the Leech lattice satisfy step 3 in rank 24. So do suitable combinations of the vectors e_i and e_i ± e_j ± e_k in rank 17 (both from the review). The reflections in them do not preserve a lattice of the required kind, so they cannot be charges of W bosons.

## What is known

- The bound: Kim, Tarazi and Vafa ([1912.06144](https://arxiv.org/abs/1912.06144)), from the anomalies of strings, with completeness and a strong distance conjecture.
- d = 8: [2306.07766](https://arxiv.org/abs/2306.07766) uses anomaly counterterms and reflective lattices to get at most 26 vector multiplets, and at most 18 if the theory decompactifies (from the review, which read it in part).
- Finite volume: argued from finiteness in [2412.03640](https://arxiv.org/abs/2412.03640). Boundaries of these moduli spaces: [2508.18401](https://arxiv.org/abs/2508.18401).
- d = 8 with two vector multiplets: [2605.19002](https://arxiv.org/abs/2605.19002) fixes the theory from protected couplings, cusps and gauge enhancement. It assumes the duality group and anomaly cancellation. This is the closest method. We read about three quarters of it, and found no change of the F⁴ equation by R² couplings there.
- Ten dimensions: U(1)⁴⁹⁶ and E8×U(1)²⁴⁸ are excluded by anomalies ([1006.1352](https://arxiv.org/abs/1006.1352)). Lemma 1 is the counterpart.
- Sets of roots with null shifts, as in TT, are known in mathematics as extended affine root systems.
- Step 3 is the Green-Schwarz condition of 1984 in the limit ε → 0. The two root systems are the same.
- SS′ and TT were not found in several short searches by us and by two reviewers.

## Weak points

- Finite volume is not a low-energy statement, and it carries most of the weight: it supplies a ten-dimensional limit.
- B3 at finite coupling. The superspace argument is given in d = 3 and sketched for 4 ≤ d ≤ 7 ([1702.01926](https://arxiv.org/abs/1702.01926)). For d = 8 and 9 use the reduction to d = 7 in RANKS.md, or the argument for all d in EQUATION.md.
- Theories without any W boson are not bounded. The lattices II_{24+k,k} and Γ = O(L) satisfy B1 and B2.
- Which of the solutions of TT exist is not explained. review78 found no counterexample among the known theories in d = 5 to 9, including ℤ_n triples and six-dimensional islands.
- Nothing follows for less supersymmetry.
