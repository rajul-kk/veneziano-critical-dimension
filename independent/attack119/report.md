# Referee report: Proposition 2 and Theorem B′ of EXCHANGE.md

**Verdict.** No fatal error in either proof.

- **Proposition 2 is correct**, and it extends with small changes to every D from 4 to 9. The extension is a proof sketch with low-level checks. If accepted, it removes hypothesis P. But the result appears to be known in substance since 1972 (judged from an abstract; I haven't read that proof).
- **Theorem B′ (D = 4) is correct at the level of standard Regge analysis.** Its weakest step, the bound s^{1+ε}, passes a numerical test. For a slightly different quantity that step isn't needed at all.

Scripts, with outputs in the matching `.txt`: `irrep.py` (light-cone algebra), `incl.py`, `byN.py`, `central.py` (gluon + any string). Each was derived separately from the project's code.

## Findings

| # | Severity | Where | Finding |
|---|---|---|---|
| 1 | gap (priority) | Prop. 2, "What is known" | Goddard, Rebbi and Thorn 1972 already generate all physical states from photon operators and rotations |
| 2 | gap (repair below) | Prop. 2, step 1 | the light-cone form of 𝓗 is asserted; a short embedding argument proves it |
| 3 | gap (repair below) | B′, step 2 | s^{1+ε} is unproved; numerically right, and avoidable |
| 4 | gap (standard) | B′, step 1 | "gives a constant times t^{−n}" is true only at leading order; the asymptotic form of F_n is a Regge argument, not a proof |
| 5 | minor | Prop. 2, steps 2-3 | momentum zero modes, R₀, parity of W |
| 6 | minor | B′, statement | mean over s, meaning of "exchange", order g⁴, P no longer needed |

## Proposition 2

### Finding 1. Priority
P. Goddard, C. Rebbi, C. B. Thorn, *Lorentz covariance and the physical states in dual-resonance models*, Nuovo Cim. A12 (1972) 425, [doi:10.1007/BF02729555](https://doi.org/10.1007/BF02729555). According to its abstract (INSPIRE), little-group rotations acting on the photon operators generate enough operators to create all physical states, for any number of dimensions, in the conventional and in the Neveu-Schwarz model. That is the mechanism and the conclusion of Proposition 2. I read only the abstract, not the proof. The longitudinal operators with their central charge are due to Brower (1972) and, for Neveu-Schwarz, Brower and Friedman (Phys. Rev. D7 (1973) 535).

*Repair.* Cite these and call Proposition 2 "a short modern proof of a result of Goddard, Rebbi and Thorn". What may be new is the irreducibility argument through R, 𝓛 and Q, and the reading "gluon trees fix the whole tower". The project does not cite the paper at present.

### Finding 2. Step 1 asserts what it should prove
"Remove the longitudinal directions" does not show that the four-dimensional physical space is the odd part of T ⊗ 𝒱 with this action of J.

*Repair.*
1. Tensor the four-dimensional states with the vacuum of any unitary internal N = 1 theory with c = 9, for example six free superfields. Four-dimensional physical states then become physical states of the critical theory.
2. In the critical theory, physical modulo null is the light-cone Fock space, positive, with the standard J^{i−} (no-ghost theorem).
3. The BRST charge contains the internal theory only through its 𝓛 and 𝓖. So the cohomology, and its light-cone form with α⁻_n ∝ 𝐋_n and ψ⁻_r ∝ 𝐆_r, splits by internal super-Virasoro modules. A state with internal vacuum lies in the module of the vacuum, so the image of 𝓗 lies in the odd half of T ⊗ 𝒱. The map is injective because the form on 𝓗 is nondegenerate.
4. The image contains the gluon and is invariant under A^i_m and J. By steps 2-5 of the proof it is everything.

This is a sketch. The smallest repair is to cite Brower-Friedman and Goddard-Rebbi-Thorn for step 1. The sketch needs no state counting, and it would also prove the count in Proposition 1 of THEOREM.md.

### Finding 5. Small points in steps 2-3
- *Zero modes.* [A^i_m, J^{j−}] also contains x^j m A^i_m/p⁺, and the 𝐋_n in J contain p·A_n. The text ignores both. They are harmless: the generators J^{j+} = x^j p⁺ and J^{+−} show that in light-cone variables W does not depend on p^i and p⁺, and the terms linear in p^j are p^k times the rotation J^{jk}. After this one may set p^i = 0.
- *R₀* does not come from the commutators, because [R_m, R_{−m}] is a number. It is J^{12} minus its A part.
- *Reflection.* Add "gluon trees conserve parity", or treat q < 0 with Q⁺.
- *Definition of W.* Say it is the span at fixed total momentum, over all chains. Generic and real momenta give the same span, since residues are polynomial in the remaining momenta.

### Checked and right
- **W is invariant under A^i_m, m ≠ 0.** Emission along the null vector from level N to N ± m is an on-shell three-point process with real momenta, because 2α'k·p = ∓m ≠ 0. It follows by taking a double residue. The operator is physical and maps null states to null states. In light-cone gauge ψ⁺ = 0, so the ψψ term drops out and the vertex acts as the bosonic mode only. The covariant operator is the same one, since it commutes with the DDF fermions.
- **The commutator.** With p^i = 0 and 𝐋, A, R modes of positive index, up to a common factor:

  [A^i_m, J^j] = δ^{ij}𝐋_m + mΣ_{n≥1}(1/n)(A^j_{−n}A^i_{m+n} − A^i_{m−n}A^j_n) + mΣ_r B^j_r B^i_{m−r}.

  The last sum vanishes for i = j by antisymmetry and is ±mR_m for i ≠ j. So i = j gives 𝐋_m, and i ≠ j gives R_m separately. Verified as a matrix identity to 2·10⁻¹⁵.
- **Subtraction.** In B^j𝐆 the A·B part becomes A^k_n ε^{jk}R_{−n}, with no normal-ordering remainder for n ≠ 0. What remains is Q^j_0. Q^j is primary of weight 2, so [𝐋_m, Q^j_0] = mQ^j_m.
- **c = 9.** [J¹, J²] = ±2(L₀ − ½)J¹² holds on the odd states to 7·10⁻¹⁵ at c = 9, and fails by order 1 at c = 8 and c = 10.
- **Steps 4 and 5.** v is an eigenvector of R₀, so it is |q⟩ ⊗ w exactly; it can't be entangled. The modes of B^− on |q⟩ give different nonzero Schur polynomials in R times |q − 1⟩, so each 𝓖_r with r ≥ 3/2 − q kills w separately. Q⁺ gives weaker conditions. For q = 0, 𝓖_{1/2}w is a super-primary because 𝓖²_{1/2} = 𝓛₁ and {𝓖_r, 𝓖_{1/2}} = 2𝓛_{r+1/2} both kill w. A super-primary in an irreducible positive module is the vacuum. The norm 2c/3 = 6 is right. All cases close.
- **Direct test.** The states reached from the gluon with A^i_m and J^{j−} alone, built explicitly:

| α'M² | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| reached with A and J | 2 | 7 | 24 | 68 | 182 |
| full odd space | 2 | 7 | 24 | 68 | 182 |
| reached with A alone | 2 | 4 | 10 | 20 | 40 |

### Extension to 5 ≤ D ≤ 9 (proof sketch)
Let d = D − 2 ≥ 3 and c = 3(10 − D)/2.
- The commutators give R^{ij}_m, the currents of so(d) at level 1. Their Sugawara tensor is the stress tensor of the d fermions, so 𝓛 and Q^j follow as before.
- The Neveu-Schwarz Fock space has only two so(d) lowest spaces, the vacuum and the vector. In the vector case take the highest-weight state. The condition is 𝓖_r w = 0 for r ≥ ½, so w is the vacuum and v is the gluon. In the vacuum case use the argument for q = 0.

`irrep.py` (with the transverse rotations added to A and J) confirms this: D = 5, 6, 7 through level 2 (3, 14, 61; 4, 25, 131; 5, 41, 252) and D = 8, 9 through level 1 (6, 63; 7, 92). The Lorentz algebra closes at c = 3(10 − D)/2 in each. The authors should write this out. P can then be removed from Theorems A and B′, and the note on D = 5, 6 covered.

## Theorem B′

### Finding 3. The bound s^{1+ε}
**The physics is right.** Squaring A(1, X, 3, Y) over Y gives one disk with order 1, X, 3, 3̄, X̄, 1̄. It is planar, and the pairs (3, 3̄) and (1, 1̄) are adjacent, so both ends exchange open strings with intercept 1. No closed string appears.

**Numerical test.** I summed |A|² over all strings Y, level by level, from the exact six-gluon disk with D = 4 polarisations. Gauge invariance, positivity and the four-gluon limit check.

| α's | 6.5 | 12.5 | 18.5 | 24.5 | 34.5 | 48.5 |
|---|---|---|---|---|---|---|
| F₂ of X = gluon, Y any (one of two equal halves, no coupling) | 5.66 | 11.7 | 18.1 | 24.7 | 35.9 | 52.1 |
| local exponent of F₂ | | 1.117 | 1.104 | 1.099 | 1.096 | 1.093 |
| local exponent of F₄ | | 1.32 | 1.24 | 1.21 | 1.19 | 1.17 |

- All exponents fall, as for s ln s. The bound needs only F₂, which is far below 11/8 = 1.375.
- F₂/s is 1.07 at α's = 48.5 and about 1.15 at 100.5 (level sum partly interpolated, `byN.py`), against a factor 1.31 for s^{11/8}.
- The angular integral was checked against an independent one at level 0 (0.3%).
- At 90° and fixed k² the density of X, summed over Y, tends to s·f(k²). The local exponent is 1.005 at α'k² = 0.05, 0.992 at 0.25 and 0.94, still rising to 1, at 1.0 (α's about 100).
- Large k is harmless. The part of F₄ (gluon + any Y) from α'k² > α's/8 falls from 0.3 to 1·10⁻⁹ between α's = 6.5 and 48.5. So k² ~ s does not spoil the moments.

This is evidence, not a uniform proof. It tests only the subtraction. The leading form F_n ~ s^{11/8}(ln s)^{n−3/2} was not tested numerically, since that needs a sum over both X and Y at large s.

**Repair that avoids the step.** Cut on k instead of on the masses. The measure (k²)²dσ is finite, with total F₂, mean ⟨k²⟩ = F₃/F₂ ~ ln s and second moment F₄/F₂ ~ (ln s)². The Paley-Zygmund inequality gives a fixed fraction of F₂ from k² ≥ ½F₃/F₂ ~ c₁ ln s (at least 3/16, using F₂ : F₃ : F₄ = 2 : 6λ : 24λ² with λ ∝ ln s). Cauchy-Schwarz on that region then gives, for every fixed μ,

> Im A^{k>μ}(s) ≥ c s^{11/8}(ln s)^{−3/2} in the mean over s,

where only intermediate pairs with transverse momentum above μ are counted, massless strings included. This uses the asymptotic forms of F₂, F₃, F₄ and no six-point estimate. I suggest it as the main statement, with Im A^{mm} as a corollary under the standard estimate. The simplest form of all is F₂(s) ≥ c s^{11/8}(ln s)^{1/2}.

### Finding 4. The form of F_n
**Claim as written.** Terms with (ε·k)(ε\*·k) are multiplied by a different constant from the others, (n + 1) times larger. So "(k²)^n gives a constant times t^{−n}" is false for the integrand as a whole. The conclusion survives, because after the k integral these terms are smaller by a factor t ~ 1/ln s than the terms with contracted polarisations.

*Repair.* Define F(b, s) by inserting e^{ik·b}, so that F_n = (−∂_b²)^n F at b = 0, for n ≥ 2. In the closed channel b is a winding: it adds a positive constant times b² to every closed weight, and the vertices change by O(b²). Hence

F(b, s) ≈ C₀ s^{11/8 − a b²}(ln s)^{−3/2}(1 + O(b²)) + (open-string part), a > 0,

and C_n = C₀ (n!)(4a)^n > 0 in two transverse dimensions, with relative corrections 1/ln s. The infrared divergence sits in the open-string part (large t, order s), so it does not touch the coefficient of s^{11/8}.

**Still not proved.** That no other corner of the moduli space exceeds the leading term is taken from Regge theory. The open corners give intercept 1 at T = 0. Lovelace's analysis and [2403.07064](https://arxiv.org/abs/2403.07064) support this, but the latter treats the critical superstring, not this loop. The text should say "standard Regge asymptotics", and list this next to s^{1+ε} as a second step used without proof.

### Finding 6. Wording
- *Mean over s.* The D = 7, 8, 9 bullet needs it too. Positivity of Im A and the Regge form of A give averages, not pointwise values.
- *"The colourless exchange grows faster …"* In D = 4 the full forward Im A is infinite, and Im A^{mm} is part of a unitarity sum, not an amplitude. Write "the massive (or k > μ) part of the unitarity sum".
- *Any completion.* Fair, with three clauses: at order g⁴; with positive-norm intermediate states; with all gluon trees unchanged. Then factorisation fixes all couplings gg → XY of the tower, and by Proposition 2 the tower is complete. Other states only add. For E₁₂, E₂₁, E₃₄, E₄₃ single-trace terms vanish and no single string or closed string contributes at this order. Decay widths are of higher order.
- *Momentum transfer.* The exact relation is tu = M_X²M_Y² + sk², which gives the stated minimum and keeps t < 0.

### Checked and right
- **Infrared.** Two gluons give s∫d²k (k²)^n/k⁴, finite for n ≥ 2. One gluon and one massive string give s∫d²k (k²)^n/k², divergent at n = 0. Two massive strings are finite. So the choice n = 2, 4 is right and F′₀ is finite at every s.
- **Ultraviolet.** At fixed s the phase space is bounded. The divergence of the loop at t → 0 multiplies polynomials in s and has no imaginary part.
- **Exponent.** ρ(p) ≈ 2π²p² at threshold and s^{11/8 − p²} give (ln s)^{−3/2}.
- **Closed tachyon.** Its trajectory has intercept 3/8, lower by one than 11/8, so it gives no faster growth, even apart from helicity. The loop with (−1)^F has intercept at most 1. No wrong sign is possible in F_n, which is a sum of squares.
- **Cauchy-Schwarz.** It holds in the averaged sense on the joint measure over s and phase space: (∫F′₂)² ≤ ∫F′₀ ∫F′₄. The powers of ln s combine correctly.

## Literature

- **Generation of states:** Goddard-Rebbi-Thorn 1972 (above); Brower 1972; Brower-Friedman 1973. Recent DDF work uses photon emission to build excited states ([2103.15301](https://arxiv.org/abs/2103.15301), [2207.01641](https://arxiv.org/abs/2207.01641)). A four-dimensional spectrum-generating algebra for the hybrid superstring is in [2507.22973](https://arxiv.org/abs/2507.22973).
- **Universal states in D = 4:** [1202.4466](https://arxiv.org/abs/1202.4466) (Feng, Lüst, Schlotterer), [1211.1018](https://arxiv.org/abs/1211.1018) (refined partition functions, universal to all compactifications with supersymmetry), [1007.2622](https://arxiv.org/abs/1007.2622) (Forcella, Hanany, Troost, covariant spectrum), [1110.1087](https://arxiv.org/abs/1110.1087) (massive states from four-gluon factorisation).
- **String trees from few assumptions:** [2312.07652](https://arxiv.org/abs/2312.07652) (multiparticle factorisation), [2612.00152](https://arxiv.org/abs/2612.00152) (Remmen and Strominger, N-point amplitudes, November 2026). These are natural inputs, since they would replace the assumed trees.
- **Non-planar loop:** Lovelace 1971; [2403.07064](https://arxiv.org/abs/2403.07064). [hep-ph/0603073](https://arxiv.org/abs/hep-ph/0603073) (Danilov and Lipatov) works with string models at D = 4 and notes that the non-planar loop violates unitarity there. [0808.0458](https://arxiv.org/abs/0808.0458) and [1105.3967](https://arxiv.org/abs/1105.3967) (Thorn; Rojas and Thorn) discuss open-string loops and closed-channel cuts for D < 10. These four should be cited.
- **Not found** in short searches: a lower bound on the growth of colour-disjoint scattering valid for any completion. Weak evidence of novelty. I read abstracts and search extracts, and part of 2403.07064.

## Ratings

| | overall | novelty |
|---|---|---|
| (1) Proposition 2 | 4 | 2 |
| (2) Theorem B′, D = 4 | 4 | 3.5 |
| Combined | 4.5 | 3.5 |

- *Why (1) is low on novelty:* by its abstract, the 1972 paper has the statement and the mechanism. If its proof turned out to be incomplete, 3 would be fair. The proof here is clean.
- *Why (2) isn't higher:* the exponent is the known non-critical cut, and positivity of further states is one line. New are the treatment of the infrared problem in D = 4 and the claim for any completion. It bounds a part of a unitarity sum at one loop and yields no particle.
- *What would raise it:* a rigorous asymptotic form of F₂, F₃, F₄, and a bound on the slope of the leading trajectory, which would turn growth into a closed-string mass.
