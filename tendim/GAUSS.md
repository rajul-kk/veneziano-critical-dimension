# Gravity from Gauss's law on the space of positions

By hand. Theorem NN: two reviews ([first](../independent/attack86/report.md), [second internal review](../independent/review76/report.md)), repairs included. Theorem OO: three reviews ([first form](../independent/attack87/report.md), [sharp form](../independent/attack88/report.md), [second internal review](../independent/review76/report.md)), repairs included. Checks: `python -B -X utf8 gauss.py` (seconds). Replaces the string trees and the four-dimensional assumption of [SLIDE.md](SLIDE.md) and [REGGE.md](REGGE.md).

**Idea.** With 16 supercharges the F⁴ coefficient of two gluon sheets behaves like an electric potential on the space of their positions. The stretched W bosons are its charges, and all have the same sign. On a closed space the total charge must vanish. Only the exchange of the gravity multiplet can supply the balancing background, and its size fixes Newton's constant. Read backwards, gravity with a single-sheet F⁴ term makes the potential curve upwards everywhere, and at weak mixing this closes the space.

## Setting

d dimensions, 4 ≤ d ≤ 9, k = 10 − d scalars φ per sheet, canonically normalised. e is the charge of the W boson between sheets i and j, with mass e|φ_i − φ_j|. The low-energy action contains Σ F_abcd t₈F^aF^bF^cF^d, normalised so that a constant electric field on one sheet gives (a/8)E⁴. So F_iiii = a/8. For a Born-Infeld action with string tension T, a = e²/T².

- **G1.** 16 supercharges. At generic positions the massless states are particles: the vector multiplets of the sheets, and possibly other neutral multiplets of spin at most 2. A spin-2 state is a symmetric tensor. (For d ≥ 6 there are multiplets with a spin-2 field of mixed symmetry and no graviton. They are excluded here.)
- **G2.** The space 𝓜 of positions of sheet i, with the others fixed, is complete and flat at leading order in e.
- **G3.** Where sheets i and j meet there is Yang-Mills theory at low energy. F_iijj has no other singularity, or only ones of the same sign.
- **G4.** (Parts 2 and 3.) F_iijj starts at order e⁴, and κ²D²/e² → 0, where D is the diameter of 𝓜 in W-mass units. This says that the range of the fields is small in Planck units.

## Theorem NN

1. *(Gravity.)* If 𝓜 is compact, there are massless neutral states besides vector multiplets, and they include the gravity multiplet. Under G4 the F⁴ term of a single sheet is not zero.
2. *(Strength.)* Let V' be the volume of 𝓜 measured in units of the W mass, and let i meet j at one point, with the smallest charge and no other singularity of F_iijj. To leading order

   **κ_d² a = (2π)^{5−d} e⁶ / (2V').**

   No string quantity enters. With further singularities of the same sign the left side is larger.
3. *(Bound.)* Let m_max be the largest value that the lightest mass of a W boson between i and j can take. Then in d = 4 **κ₄² a ≥ 6e⁶/(π² m_max⁶)**.
4. *(Without gravity.)* If there is no gravity multiplet and F_iijj ≥ 0, then 𝓜 has at least three non-compact directions. So d ≤ 7.

*Proof.*
1. Expand around a generic point. The amplitude with F_i²F_j² and two more scalars φ_i, summed over their directions, has no local supersymmetric completion. So it is fixed by its poles. Without gravity the massless neutral vector multiplets have no cubic couplings, and there is no pole of this order: the amplitude is p⁴, while two F⁴ vertices give p⁶ and neutral loops p^{d+4}. Hence ΔF_iijj = 0 at regular points ([1503.02077](https://arxiv.org/abs/1503.02077), section 4.1, for one relative multiplet; [hep-th/9903049](https://arxiv.org/abs/hep-th/9903049) for each sheet of SU(N) in quantum mechanics, and by reduction on a torus for the other dimensions).
   - Near the meeting point the W loop gives F_iijj = e⁴Γ(4 − d/2)(4π)^{−d/2}m^{d−8} (a logarithm for d = 8, −|m| for d = 9). In every d this is the potential of a point charge, −ΔF_iijj = 4π^{5−d}2^{−d}e⁶ e^{−k} δ(φ).
   - On a compact space the integral of ΔF vanishes, and the charge does not. So there is a pole, and a state that couples to two photons of the same sheet. Among neutral massless multiplets only the gravity multiplet does. (Bulk vectors: the cubic coupling is antisymmetric. Gravitino multiplets: the total helicity would be half-integer.) Under G4 the pole joins F_j² to F_i²φ_i², so F_iiii ≠ 0.
2. With the gravity multiplet the equation is known, up to the dilaton ([1608.01660](https://arxiv.org/abs/1608.01660) eq. 4, [1702.01926](https://arxiv.org/abs/1702.01926) eq. 2.23, [1508.07305](https://arxiv.org/abs/1508.07305) eq. 4.39):

   D²_{ef}F_abcd = ((2 − k)/4) δ_{ef}F_abcd + (4 − k) δ_{(e|(a}F_{bcd)|f)} + 3 δ_{(ab}F_{cd)ef}.

   Here D = ½∂/∂θ with θ = κφ, from the kinetic term of half-maximal supergravity. For e = f = i and abcd = iijj this gives

   Δ_φ F_iijj = 4κ²[½F_iiii + (3 − 3k/4)F_iijj].

   For d ≥ 5 a moduli-independent term δ_{(ab}δ_{cd)}, as from heterotic trees, does not obey the equation. It has F_iijj = F_iiii/3, so G4 excludes it at leading order. The second term is smaller than the first by κ²D²/e². (Its coefficient holds along geodesics. On a flat torus of Wilson lines, which is not geodesic, it is 3 in the heterotic examples computed.) In d = 4 a constant from supergravity loops is also of higher order. Integrate over 𝓜: 4κ²(a/16)V_φ = 4π^{5−d}2^{−d}e⁶e^{−k}, and V' = e^k V_φ.
3. A ball of radius m_max covers 𝓜, so V' ≤ π³m_max⁶/6.
4. F_iijj ≥ 0 satisfies −ΔF ≥ 0 and is not constant. A flat space with at most two non-compact directions has no such function (it is parabolic). ∎

## Theorem OO (gravity closes the space at weak mixing)

Now compactness is not assumed. Moving sheet i alone, by parallel transport, sweeps out a hyperbolic space H^k of curvature −κ², flat for κφ ≪ 1. On it a = 8F_iiii and F_iijj obey the equation of part 2 exactly in κφ:

ΔF_iijj = κ²[a/4 + μF_iijj], Δa = κ²λa, with μ = 12 − 3k, λ = 30 − 5k,

apart from point charges of positive sign: where i meets j in the first, where i meets any sheet or its own mirror image in the second. Two conditions are understood:
- A moduli-independent term c δ_{(ab}δ_{cd)}, as from heterotic trees, is first removed from both. So a means the physical coefficient minus 8c. The equations do not fix c in d = 4.
- In d = 4 supergravity loops add constants S and 40S to the right sides. The second has the wrong sign for step 2. The second-model review keeps both: for η ≤ 0.0313 their total effect helps and no condition on S is needed, and near the threshold 1/24 one needs S ≪ 9κ²(η₀ − η)a.

*Let κ > 0 and η < η₀ = 1/(8(9 − k)). Consider a ball in H^k in which i does not meet j, a > 0 and |F_iijj| ≤ ηa. Then its radius is at most R₁ + R₂, where*
- *R₁ is the radius at which the first Dirichlet eigenvalue of −Δ equals κ²(1/(4η) − μ);*
- *R₂ solves A_μ(R₂)/A_λ(R₂) = 1 − η/η₀, with A_ν the radial solution of ΔA = κ²νA, A(0) = 1.*

*(Averaging about the original centre gives a smaller radius, computed in the review: 4.00, 5.73, 7.27, 8.70, 10.08, 11.41 times √η/κ for k = 1 to 6.)*

*For small η, R₁ + R₂ → (2j + √(8k))√η/κ, with j the first zero of the Bessel function J_{k/2−1}. The threshold η₀ cannot be raised.*

*In words: with gravity, two sheets either meet or mix strongly (|F_iijj| > ηa) within a distance of order √η in Planck units. If |F_iijj| ≤ ηa everywhere outside a bounded neighbourhood of one meeting, every point is within that distance of it. This bounds a covering radius on H^k. It does not make H^k/Γ compact of that size, which is impossible for k ≥ 2. The small closed spaces are flat tori, see [RANK.md](RANK.md).*

*Proof.*
1. *A point with F_iijj ≥ 0 lies within R₁ of the centre.* Otherwise u = −F_iijj > 0 on a larger ball. There a ≥ u/η, so −Δu ≥ κ²(1/(4η) − μ)u, and the first Dirichlet eigenvalue is at least that. Beyond R₁ it is not. (R₁ is finite: 1/(4η₀) − μ = 6 + k is above (k − 1)²/4, the limit of the eigenvalue for large balls, for k ≤ 6.)
2. *Averages around that point.* Let ā, F̄ be averages over spheres of radius r. As a has positive charges, ā/A_λ does not increase with r. So ā(r) ≥ ā(R)A_λ(r)/A_λ(R) for r < R. The averaged equation for F̄ has a positive Green's function, since A_μ > 0: −μ is at most (k − 1)²/4 for every k (3 < 4 for k = 5, 6 < 6.25 for k = 6). Also F̄(0) ≥ 0. Hence F̄(R) is at least the solution with source ā(R)A_λ/(4A_λ(R)), and this is η₀ā(R)(1 − A_μ(R)/A_λ(R)).
3. As F̄ ≤ ηā, A_μ/A_λ ≥ 1 − η/η₀ at R. The ratio falls from 1 to 0, since λ − μ = 18 − 2k > 0. So R ≤ R₂.
4. *Optimal.* F_iijj = η₀a solves both equations everywhere. The heterotic SO(32) string on a circle realises this ratio along the radius of the circle, at a special Wilson line (computed in the review). ∎

*How strong is the condition?* If the F⁴ terms start at tree level for one sheet and at one loop for two, as for branes, η is of order e² where no states charged under both are light. In general it is an assumption:
- Positivity for two sheets gives only 0 ≤ F_iijj ≤ √(F_iiii F_jjjj), so η ≤ 1/8, and that without the graviton pole. This is above η₀ for every k, and the extremal solution of step 4 obeys it. So these bounds cannot close the space.
- *Sheets that never meet.* Take i and j in different E8 factors of the heterotic string, with no Wilson line for j. They meet nowhere on the leaf. There F_iijj = −(a/48)cosh²(κr) on a large torus, so the mixing becomes strong instead. The theorem holds, but closure does not follow from it.

**With NN, at weak coupling:** a closed space with a meeting point needs gravity with a > 0. In the other direction, gravity with a > 0 and |F_iijj| ≤ ηa, η → 0, away from one meeting closes the space.

*Where it does not apply.* The Narain moduli space of the heterotic string is not compact, but towards its ends |F_iijj|/a grows for generic Wilson lines.

## Checks

- *Constant.* Part 2 uses only the supergravity equation and the W loop. D-branes on a torus (tension, charge and Newton's constant) give the same number for d = 4 to 9.
- *Independent test* (from the review). Type I theory on T^k/ℤ₂, computed in its heterotic SO(32) dual without the equation or D-brane tensions, gives the same constant for d = 4 to 9.
- *Theorem OO in string theory* (from the review). For the heterotic SO(32) string on a circle the equation for F_iijj holds on the curved leaf to 8 digits.
- *G4 is needed.* For two directions in different E8 factors of the heterotic string on a torus, sheets i and j do not meet at any Wilson line. The charge is zero, and the two terms of the equation cancel: |F_iijj| = a/48. Part 2 does not apply.
- *Averaging in the equation.* Its trace reproduces eq. 3.27 of 1702.01926 with weight-one symmetrisation.
- *Theorem JJ.* With a = e²/T² and g² = 2e², part 3 becomes κ₄² ≥ 3g⁴/(8π⁴α'²m_max⁶).
- *Known theories without gravity.* N = 4 Yang-Mills theory has six non-compact directions, (2,0) theories on a circle five, little string theories four. All satisfy part 4.

## What is known

The harmonic equation, the equation with gravity and its infinite-volume limit are known. 1508.07305 notes that graviton exchange drops out when the internal volume is infinite. That branes with at most two transverse directions do not decouple from gravity is familiar. [2110.10157](https://arxiv.org/abs/2110.10157) argues from gravity to compactness with black-hole entropy, for branes that do not fill space. With eight supercharges little string theories have compact Coulomb branches without gravity ([hep-th/9909219](https://arxiv.org/abs/hep-th/9909219)), so 16 are essential. The direction from compactness to gravity, and part 2 as a relation between low-energy quantities, were not found in short searches.

## Weak points

- NN takes compactness as an input. OO trades it for gravity with a > 0, weak mixing and one meeting point. Weak mixing is not derived.
- The equation with gravity follows from integrability on the moduli space (1702.01926). The superspace argument there covers d = 4 to 7. For d = 8 and 9 the support is the string integral.
- OO needs the equation to hold on the whole ball. Orientifolds, strings with reduced rank and the dilaton-axion in d = 4 have not been tested.
- Part 4 for d = 8 and 9 assumes that F_iijj ≥ 0 holds on all of 𝓜, although the gauge theory is not renormalisable.
- G1 excludes interacting massless sectors that are not particles.
- Without supersymmetry nothing follows, so this says nothing about the real world.

Ratings by the reviews: NN 5 with the repairs, OO 5 with the repairs, together 5.5. Whole chain 5.5. Deriving |F_iijj| < η₀a from low-energy principles would raise it most.
