# Attack on NOSCATTER.md, statement 5

**Verdict: no fatal error found. The theorem survives.** The proof text has two gaps, both filled below in a few lines, and some wording to fix.

Scripts (own code, nothing imported from `desitter/`): `einstein_check.py` (7 s), `expand_check.py order3|0..5|planes` (18 to 45 s per item), `planes_and_solution3.py` (8 s).

| Evidence | What |
|---|---|
| Verified by machine | equations and constraints, sign and constant of E, div E, orders 3 to 5 at sample points, M = 0 on planes at 4 data points, the statement 3 orbit |
| Argued by hand | uniformity, normaliser and orientation, transitive groups on S³, the non-compact conformal group remark, the self-dual corollary, orientability in statement 1 |
| Suspected only | that the potential in section 2 is a proved property of the map (seen at 6 points; symplecticity assumed) |
| Not checked | global claims of statement 2; the interval certificates (python-flint is missing) |

## 1. Equations: SURVIVES (verified symbolically)
- The 4D Ricci tensor, computed from frame commutators, equals 3g in every component once the system and its two constraints C = uw − u'q + Ric₀ = 0 and u'² = 1 + u⁴q²/6 − u²R/6 are inserted.
- C' = 0 and H' = −(u³/3) q·C, so the constraints propagate. At u = 0 they say exactly q = Ric₀ and u' = ±1.
- Electric Weyl part = −[u³w + u⁴(q²)₀]. So E = −w at both ends, with the same constant, because |u'| = 1 at both. Never scattering with φ = id is β₊ = β₋, w₊ = −w₋.
- COSMETIC: the file states these equations without derivation and does not mention the constraints.

## 2. Expansion: SURVIVES (verified numerically to many digits)
Method: 60-digit Taylor integration at amplitudes about 1e-4, then a Vandermonde fit.

| Quantity | Largest relative error |
|---|---|
| Order 3, 3 random data | 2e-16 |
| Order 4 on the cone, 6 points (absolute) | 1e-10 |
| Order 4 after the shift (should vanish; absolute) | 3e-10 |
| The two order 5 combinations, 6 points incl. c = 0, s = 0, p = 0, and near f = 0 | 2e-11 |

The shift used here is a different transversal from the script's, so independence of that choice is tested too.

**Extra structure the file misses.** On the cone, order 5 is the symplectic gradient of one potential,
P = (π/6) f² (576c²+s²)²(80640c²+131s²)/331776. The two printed combinations are its (p, r) gradient (checked exactly). Its (c, s) derivative correctly predicts a third combination of M₅ that the file does not use (checked to 4e-11).
This is what a symplectic map (up to w → −w) would give. I did not prove symplecticity.

## 3. Uniformity: SURVIVES (by hand)
- Analyticity: right side analytic, u = 0 regular, u' = −1 at landing, so the landing time is analytic.
- Cone: gradient of Yx − Xy is not zero away from 0; its link is a smooth compact torus. v vanishes only at 0.
- δ: M(ρz)/ρ³ is analytic in (ρ, z) down to ρ = 0; its leading term has zeros on the unit sphere only on the cone; compactness gives δ → 0; the v-component has δ-derivative −4π|v|²∂_νΔ ≠ 0. The solution is uniform on the link.
- Blindness: the pair of functionals (s, c) kills v at the base point z₀. Further shifts enter order 5 only through a multiple of v(z₀). True.
- Division by f: f has three distinct linear factors, so its zeros on the link are simple and never coincide. The quotient is analytic. p(p+2r) = r(2p+r) = 0 forces p = r = 0; the prefactor is positive for (c,s) ≠ 0, including c = 0 and s = 0.
- Accumulation at 0 is excluded by the same uniform bound.
- WRONG DETAIL (wording): the proof opens with "M ... vanishes **exactly** on the three planes", which is the conclusion. It must say "vanishes identically on".
- WRONG DETAIL (wording): "two axes equal" must mean β_i = β_j **and** w_i = w_j. Data with β₁ = β₂, w₁ ≠ w₂ have two equal axes at I⁻ but do scatter.
- COSMETIC: M = 0 on the planes is quoted from statement 2, whose proof is the longest and least checked here. It is not needed: the biaxial family S = r²+n², V = r⁴+(6n²−1)r²+2mr+n²−3n⁴ has fibre/base ratio 4n² at both ends and electric part −2m/r³, odd in r. (n, m) covers the plane. Ric = 3g was checked at sample points for one n, two m. Direct integration gives |M| < 1e-52 at four points of two different planes, sizes up to 0.4, against 0.34 for β₁ = β₂ with w₁ ≠ w₂.

## 4. Other identifications: SURVIVES, with one GAP
GAP (filled here): "φ is an isometry, so it matches eigenvalues, z₊ = σz₋" skips why one permutation serves both β and w, and why φ respects left-invariance.
- h₋ not round: the identity component of Isom is SU(2)_L or SU(2)_L×U(1); SU(2)_L is its commutator subgroup (or all of it), so φ normalises it. The normaliser of SU(2)_L in Diff(S³) is SU(2)_L·SU(2)_R. So φ is orientation-preserving and acts on left-invariant tensors by one rotation, which matches the pairs (β_i, w_i) jointly.
- Conformal to isometry: |Cotton|^{2/3}h is conformally invariant. Near the round metric Cotton is a non-zero multiple of β plus O(β²), so it is not zero. Both volumes are 1, so the scale is 1.
- h₋ round, E ≠ 0: use |E|^{2/3}h. φ lies in O(4). Orientation reversal turns left- into right-invariant tensors, and a trace-free tensor invariant under both sides is 0. So φ is again one rotation.
- Time orientation: φ goes from I⁻ to I⁺ by definition and both ends share SU(2)_L. No problem.
- Permutations: 3-cycle |z−σz| ≥ const·ρ, true. Transposition |z−σz| = 2dist(z,F), true. DM = O(ρ²) and M = 0 on F give |M| ≤ const·ρ²dist(z,F), true.

## 5. "Homogeneous" = diagonal: true, but a GAP in the text
Not said anywhere, and needed. In an h-orthonormal frame with structure matrix diag(n₁,n₂,n₃), div E = ((n₃−n₂)E₂₃, (n₁−n₃)E₁₃, (n₂−n₁)E₁₂) (symbolic check). So div E = 0 makes E diagonal between unequal n_i; inside an equal pair, or for round h, rotate the frame. Hence every left-invariant (h, E) is simultaneously diagonal, and uniqueness keeps the evolution diagonal.
Every connected transitive group on S³ contains a simply transitive SU(2), so all homogeneous cases with I = S³ are covered. A non-compact conformal group is impossible unless E = 0 on the round sphere.
Kantowski-Sachs, other Bianchi types and quotients are outside the setting (I = S³). The theorem should say "homogeneous, with I^± = S³".

## Rest of the file
- Statement 3: SURVIVES. My integrator reproduces the half time 2.35742489042381, β₁−β₂ = 2e-16, w₃ = 5e-15 and the final shape. The interval certificate itself was not run (python-flint is not installed).
- Statement 4 undersells: Theorem 5 **proves** the self-dual part now marked [C]. Self-dual w is an S₃-equivariant function of β, so near de Sitter a self-dual universe with three different axes is off the planes and scatters.
- WRONG DETAIL, statement 1: "closes up into circle × S³" needs φ orientation-preserving. Otherwise the result is the non-orientable S³ bundle over the circle. Homogeneous cases are fine by section 4.
- WRONG DETAIL, attribution: Anderson's Example 4.1 is the one-parameter self-dual curve E in (2/3, (2+√3)/3), not the two-parameter Taub-NUT-de Sitter family. He adds that the corresponding AdS Bianchi IX metrics "are also self-dual", so his expectation probably concerns self-dual ones; the self-dual result is the one that answers him.
- Suspected only: statement 2's global claims (twist nowhere zero, shift globally defined) were read, not checked.

## 6. Novelty
arXiv abstract searches (Bianchi IX with de Sitter / scattering / positive Λ; asymptotically de Sitter with scattering; Taub-NUT-de Sitter) and four web searches found no earlier proof and no higher-order I⁻ to I⁺ map for Bianchi IX. Not exhaustive. Should be cited:
- [2410.01558](https://arxiv.org/abs/2410.01558), Cicortas: nonlinear scattering map near de Sitter, even spatial dimension.
- [2605.03481](https://arxiv.org/abs/2605.03481), Leimbacher: solutions near de Sitter against data at the conformal boundary, n ≥ 3.
- [0710.4297](https://arxiv.org/abs/0710.4297), Beyer's thesis (2007): solves from data at J⁺ on S³; section 4.4.2 describes the two-parameter Taub-NUT-de Sitter family with Berger spheres at both infinities. I found no three-axis evolution and no comparison of E at the two ends in the parts read. It also says Anderson's claims about the degenerate Taub-NUT cases are false, which matters for the remark on how the family degenerates.
- [1610.01497](https://arxiv.org/abs/1610.01497), double-squashed S³ boundaries, numerical, Euclidean / no-boundary (from the search summary; not read in full).

## Rating
- Theorem 5: **4/10**. Correct, clean, apparently new. It concerns a 4-parameter ODE family, ρ₀ is not computed, and the method is finite computer algebra.
- NOSCATTER.md as a whole: **5/10**. The certified Petrov I counterexample, with the local converse beside it, is the interesting pair. A converse without symmetry near de Sitter would move it to 6-7.
