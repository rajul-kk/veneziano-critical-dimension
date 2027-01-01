# The numbers of vector multiplets in eight and nine dimensions

By hand, with checks: `python -B -X utf8 ranks.py` (seconds). Attacked twice ([WW](../independent/attack94/report.md), [XX](../independent/attack95/report.md)) and reviewed a second time internally ([report](../independent/review79/report.md)), each with its own exact checks. Repairs are included. Builds on SS′ and TT in [BOUND.md](BOUND.md). The second cusp and the exclusion of B2 for k = 2 come from [attack93](../independent/attack93/report.md), the reduction to d = 7 from attack94. Both were rederived.

## Theorem WW

*Assume B1, B2, B4 in d dimensions, and B3 in d dimensions for d ≤ 7, in 7 dimensions for d = 8 and 9. Then:*

| d | Number of vector multiplets | With the parity rule | Known theories |
|---|---|---|---|
| 9 | ≤ 4, or 9, 10, 17 | 1, 3, **9, 17** | 1, 9, 17 |
| 8 | ≤ 5, or 9, 10, 11, 18 (11 is excluded by YY′ in [NINERANK.md](NINERANK.md)) | 2, 4, **10, 18** | 2, 10, 18 |

*For every d from 4 to 9, N_V ≤ k + 3, or N = N_V − k is at most 10, or 12, or 16. 12 needs d ≤ 7.*

Nothing is derived below N_V = k + 4. The known theories with N_V = 1 in d = 9 do not even satisfy B1. The parity rule is that of global anomalies, as quoted in [2008.11729](https://arxiv.org/abs/2008.11729).

*Proof.* For N_V ≥ k + 4 the region of SS′ exists, with N ≥ 4.
1. *Reduction to seven dimensions.* Put a theory in d = 8 or 9 on circles down to d = 7, and use SS′ and TT there, for the null space Λ plus the null vectors ℓ of the circles. K stays the same. The W charges are Q + nℓ with all n, because a field on a circle without a twist has every momentum n. At the null space Λ ⊕ ℤℓ the averaging needs no finite volume in d = 7: the shifts come from the theory in d = 8 or 9 and from the periods of the Wilson lines and of the B-field on the circles. So the shift sets of e_i ± e_j, 2e_i and e_i all gain ℤℓ. Then s stays, p doubles with each circle, and 2^{6−k}p does not change. The densities of F4 and G2 do not change either. So the results of SS′ and TT hold with the k of the theory in d = 8 or 9.
2. *B2 needs k ≥ 3.* A component B2 needs A = 8B in the notation of Lemma 3. The two pairs of orthogonal roots cannot both contain doubled roots, because 2(Q,R)/R² is an integer. So after a rotation by 45° doubled roots occur only on e_1 and e_2. Choose lifts with 0 among the shifts of e_1 − e_2 and among those of e_1 (or 2e_1). The reflections in these two then make the shift sets of e_1 − e_2 and e_1 + e_2 equal. Let G be the lattice they generate. The set is closed under n → 2m − n, so it is a union of classes of G/2G. For k = 1 it is all of G, for k = 2 it is 3 or 4 classes. If it is all of G, then A/B = s + 2^{6−k}p with s, p ≤ 2^k, which is never 8 for k ≤ 2. If it is 3 classes, then s, p ≤ 1 and A/B = (4/3)(s + 16p), again not 8. (All cases enumerated in review78 and attack94.)
3. *The list from one cusp.* One component: A_n, E6, E7 fail, and F4 needs k ≥ 3. E8 has N = 8. For D, B, C, BC solve TT with p + s ≤ 2^k: N = 16, 15 for k = 1, and 16, 15, 14, 8, 7 for k = 2. Two components: each gives c(x²)³, so it is A1, B2, G2, F4 or E8. (A2 leaves a cos 6θ.) For k ≤ 2 only A1 and E8 are left, so N = 2, 9 or 16.
4. *Which lattices.* Let the system be of type B, C, BC, D with rank N at one cusp, in units where e_i ± e_j has norm 2. Since 2(Q,R)/R² is an integer, K contains D_N and lies in its dual D_N*. So K is D_N, ℤ^N or D_N*, or for even N one of the lattices D_N⁺. In D_N⁺ neither e_i nor (by the same integrality) 2e_i is a W charge, so p = s = 0 and N = 16.
5. *A second cusp of the same theory.* Let 11 ≤ N ≤ 16 and K one of the first three. Keep the W charge Q over e_1 − e_2 fixed. Over the 2-adic integers ℤ⁹ and E8 + ℤ are isometric. So a 2-adic rotation h of the last 9 coordinates takes ℤ^N to E8 + ℤ^{N−8}. It can be taken from the spin group, because the reflections of ℤ₂⁹ have all spinor norms. Let h act trivially on Λ and a rational partner of it. The spin group of Q^⊥ is not compact at infinity. By strong approximation it has a rational element g close to h at the prime 2, which preserves L at all other primes. Then gΛ is another null space of L ⊗ ℚ, orthogonal to the same Q. Its quotient in L is, by g⁻¹, the quotient of g⁻¹L at Λ. That is K at the other primes and h⁻¹K at 2. So how L is glued together does not matter, and gL = L is not needed. The new quotient is E8 + D_{N−8}, E8 + ℤ^{N−8} or E8 + D*_{N−8}.
6. *Contradiction.* SS′ holds at every null space of rank k orthogonal to a W charge, so also at gΛ. The reflections of the new quotient split into those of E8 and those of the rest. So there are two components, each irreducible of full rank. Of the subsystems of E8 only E8 itself passes. For ranks N − 8 = 3 to 8 the rest has reflections of type B only, which fail, except F4 for D_4 and D_4*. So N = 12 with k ≥ 3 is left. For N = 16 K is D16⁺ or has the root system E8 + E8.
7. So for k = 1 N is 8, 9 or 16, and for k = 2 it is 7, 8, 9 or 16. Add k. ∎

**The equation in d = 8 and 9.** The F⁴ equation itself also follows from the one in d = 7. The appendix on the degeneration limit in [1702.01926](https://arxiv.org/abs/1702.01926) shows that at large radius R the coefficient is R times a solution of the same equation for one circle less, plus a constant term of relative order R^{q−7}. WW does not need this.

## Theorem XX (the charge lattice)

*Assumptions as in WW, 4 ≤ d ≤ 9, k = 10 − d. The quadratic form on L is fixed up to a scale.*
- *If N_V = 26 − d, the maximal number, then L is the even unimodular lattice II_{26−d,10−d}.* This is the Narain lattice of heterotic strings on a torus.
- *If d = 9 and N_V = 9, then L is II_{9,1}.* This is the charge lattice of the CHL string in nine dimensions.

*Proof.* Say that a null space Λ of rank k is allowed if it is orthogonal to a W charge Q. SS′ and TT hold at every allowed Λ.

1. *Changing the cusp.* Let p be a prime and Λ'_p any null space of rank k of L ⊗ ℚ_p, orthogonal to Q. The spin group of Q^⊥ over ℚ_p acts transitively on these. As in step 5 of WW there is an allowed null space Λ' of L ⊗ ℚ whose quotient K' looks at p like the quotient of L_p at Λ'_p, and at all other primes like K. The same holds for finitely many primes together. K' is one of the lattices allowed by WW.

   *Every class occurs.* Let K' be a positive lattice with a vector Q', and let (K',Q') be isometric to (K,Q) at every prime. Then K' is the quotient at some allowed null space, with Q' in the place of Q. Indeed, by Hasse and Witt K' lies in K ⊗ ℚ with Q' = Q, and K'_p = h_p K_p with h_p fixing Q. Here h_p = 1 for almost all p, and det h_p = 1 can be reached with a reflection of K_p that fixes Q. Let t be the spinor norm of h_p. Let h_p act on Λ_p as diag(t, 1, …, 1) and dually on a null partner of Λ_p. The product has trivial spinor norm, so it comes from the spin group of Q^⊥. It preserves Λ_p and acts as h_p on the quotient. Strong approximation then gives Λ' as before. (The scaling on Λ is needed: from D16⁺ to E8 + E8 the spinor norm of h_2 is odd.)
2. *The start, for N = 16.* By WW, K is D16⁺ or has the root system E8 + E8. D16⁺ and E8 ⊕ E8 are in one genus, also as pairs with a root, so by step 1 one can move to the second case. Take Q in the first E8, with norm 2. Let the roots of the other E8 have norm 2ℓ, with ℓ a positive rational number. Since 2(X,R)/R² is an integer for all charges X, K is E8 ⊕ E8(ℓ).
3. *ℓ = 1.* Write H for the hyperbolic plane over ℤ_p. E8 is H⁴ at every p, so K is H⁴ ⊕ H(ℓ)⁴. Let G be a positive lattice of rank 8 that is H² ⊕ H(ℓ)² at every p, with a vector q of norm 2 like Q. It exists: E8(ℓ) ⊗ ℚ is E8 ⊗ ℚ by Hasse and Minkowski, and a lattice in this space may be chosen freely at finitely many primes, also inside q^⊥. Then (G ⊕ G, q) is in the genus of (K, Q), so it occurs by step 1. By WW and step 2 G ⊕ G is D16⁺ or E8(a) ⊕ E8(b). The decomposition of a positive lattice into indecomposable ones is unique, and D16⁺ is indecomposable. So G is E8(a). The W charge q is a root of it with norm 2, so a = 1 and det G = 1. But det G = ℓ⁴. So ℓ = 1.
4. *Splitting.* Now K = E8 ⊕ E8, or K = E8 for d = 9 and N_V = 9 (for k = 1 and N = 8 TT leaves only E8). Lift the simple roots to W charges in L. The lifts span a copy K̃ of K in L, because Λ is null and orthogonal to them. (X,R) is an integer for every X in L and every such W charge R of norm 2. As K̃ is unimodular, L = K̃ ⊕ P, with P of signature (k,k). From here on let Q be one of the lifted simple roots, so Q lies in K̃.
5. *P is even and unimodular.* Fix p. K̃_p is H⁸ (or H⁴), and Q can be put into the first H. The other H⁷ (or H³) is orthogonal to Q. As k ≤ 6 (or k = 1), there is a null space Λ'_p of rank k inside it, with quotient K̃_p → H^{8−k} (or H³). So the quotient of L_p at Λ'_p is H^{8−k} ⊕ P_p (or H³ ⊕ P_p). By step 1 it belongs to an allowed K'. By steps 2 and 3 K' is M(c) with M even and unimodular. In M(c) every W charge has norm 2c, because 2(X,R)/R² is an integer for all X. Q has norm 2, so c = 1. So P_p is even and unimodular, for every p.
6. So L is even, unimodular and indefinite, and such a lattice is determined by its signature. ∎

The moduli space is then that of heterotic strings up to the choice of a subgroup Γ of finite index. The theorem does not show that the whole theory is the heterotic string, nor that every point of L carries a state. In d = 4 L is the electric lattice, and nothing is said on the SL(2) factor. In d = 5 the vector dual to the B-field is not counted in N_V + k.

## What is new and what is not

- The numbers are known. Montero and Vafa ([2008.11729](https://arxiv.org/abs/2008.11729)) derive them from the cobordism conjecture, an exact parity symmetry and anomalies, without the extra values 3 and 4. Here cobordism is replaced by finite volume, the F⁴ equation and one W boson.
- XX in d = 9: 2008.11729 (section 5) notes that the known lattices are self-dual and asks for "an underlying reason for self-duality". XX gives one for N_V = 17 and 9. [2303.13585](https://arxiv.org/abs/2303.13585) claims to fix the lattice in d = 9 from Swampland conjectures, and [2110.10157](https://arxiv.org/abs/2110.10157) that all theories in d > 7 are string theories. So the result in d = 9 is not new, the route is.
- XX in d = 8: [2306.07766](https://arxiv.org/abs/2306.07766) uses reflective lattices and anomalies. For 18 vector multiplets it is left with five more lattices of level 2, without a string realisation. XX removes them, under its own assumptions. Reflective modular forms are classified through root systems at cusps in [2301.12606](https://arxiv.org/abs/2301.12606).
- That N_V − k is at most 10, or 12, or 16 in d = 4 to 7 was not found in the literature. Two short searches by the reviewer found no earlier use of a second cusp for this purpose. Comparing root systems at all cusps is standard in the theory of reflective lattices.

## Weak points

- Finite volume (B1). Without it nothing remains.
- The F⁴ equation in 4 ≤ d ≤ 7 is argued from superspace in the literature, not proved in every detail.
- F is assumed to be a tree term plus a term independent of the dilaton, in the string frame.
- The parity rules are quoted.
- The values 3 and 4 lie below the threshold N_V ≥ k + 4. There the lattice need not have the null vectors.
- N_V = 15 in d = 7, with U³ + D12, passes at both kinds of cusp and is not a known theory. So the method does not fix the ranks in d = 7. A second candidate, U³ + D12*(2), fails at a third cusp with quotient D4 + D8 (attack94).
- II_{10,2} in d = 8 and II_{11,3} in d = 7 pass at every cusp and belong to no known theory. The equation even has a solution for all moduli there, the theta lift of E₄/Δ (attack95). So this method alone cannot find the lattice of the CHL string below nine dimensions.
