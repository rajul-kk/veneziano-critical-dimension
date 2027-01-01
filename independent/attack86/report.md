# Attack on Theorem NN (`tendim/GAUSS.md`)

Check: `python -B -X utf8 check.py` (2 s). **(C)** computed, **(A)** argued, **(Q)** quoted from the LaTeX sources.

**Result.** Not broken. The gravity statement and the constant survive, the constant in a new independent test. The hypothesis "κ² is small" is too weak and must be changed.

## 1. Verdicts

| Item | Verdict | Basis |
|---|---|---|
| 1. ΔF_iijj = 0 without gravity, several sheets | survives, better citation needed | Q, A |
| 2a. Only the gravity multiplet sources the background | survives, reason to be added | C (d = 4), A |
| 2b. "F_iiii is not zero" | **repairable** | A |
| 3. Constant, sign, k = q, d = 4..9 | survives | C |
| 3. "To leading order" and the dilaton | **repairable** | C, A |
| 4. Reflections, fixed points, 𝓜 = T^k/ℤ₂ | survives | C, A |
| 5. Parts 3 and 4 | survive; positivity in part 4 is an input | A |
| 6. Novelty | direction and formula not found | Q, short searches |

## 2. Lines that fail, and repairs

**G4, "κ² is small"; proof of 2, "The second term is of higher order in e".** The dropped term is 4κ²(3 − 3k/4)F_iijj ~ κ²e⁴D^(2−k), with D the diameter of 𝓜 in W-mass units. The charge density is ~ e⁶D^(−k). The ratio is κ²D²/e², which small κ² and small e do not control. It is the squared field range in Planck units. For d = 4, 5 the dropped term alone could balance the charge, with F_iiii = 0.
*Repair:* replace "κ² is small" by **κ²D²/e² → 0**. The same condition makes 𝓜 flat (G2). Existence of gravity needs only G2.

**"With the gravity multiplet the equation is known".** For d ≥ 5 the quoted equation ignores the dilaton. A moduli-independent term F_abcd ∝ δ_(ab)δ_(cd), which heterotic trees produce, violates it by (6 − k)/4 (C).
*Repair:* reduction to three dimensions suggests that only such terms carry another dilaton weight (A). They have F_iijj = F_iiii/3, so "F_iijj starts at order e⁴" keeps them out of a at leading order.

**Weak point 3 ("fixed ... from superstring integrals").** 1702.01926 fixes all three coefficients by integrability on the coset (Q). Its superspace argument is stated for d = 4..7 only. For d = 8, 9 the evidence is the lattice integral and section 3 below. Eq. 3.1 of 1508.07305 has undetermined coefficients.

**Step 1, "argued here".** For SU(N), Sethi and Stern ([hep-th/9903049](https://arxiv.org/abs/hep-th/9903049)) show in quantum mechanics that the top fermion term of v⁴ is harmonic along each Cartan direction separately (Q). Reducing the d-dimensional theory on a large torus gives d = 4..9 (A).

## 3. Points attacked without success

**Poles and loops (A).** Without gravity, neutral vector multiplets have no two-derivative interactions. Two F⁴ vertices joined by a propagator give p⁶, and their loop gives p^(d+4), hence p⁸ log p in d = 4. The amplitude in question is p⁴, below D²F⁴. No counting in e is needed.

**Other multiplets.**
- *Gravitino:* two vector multiplets and one gravitino multiplet give half-integer total helicity in every component (C), so the coupling vanishes. Higher d follows by reduction.
- *Bulk vectors:* the cubic coupling is antisymmetric, so jjX = 0.
- *Tensors:* 6d tensor multiplets belong to (2,0), which has no vector multiplets.
- *Higher spin:* excluded only by the usual soft theorems. Add to G1.

**The constant.** The supergravity kinetic term is −(∂θ)²/(2κ²), so θ = κφ and D = ½∂/∂θ (A). F_iiii = a/8, and (E_i − E_j)⁴ gives 6F_iijj with F_iijj equal to the loop (A). Both sides scale alike under a change of frame.

*New test (C).* Type I theory with 16 sheets on T^k/ℤ₂ is the heterotic SO(32) string. There a comes from the one-loop integral, κ from g² = 4κ²/α', and V' from the Wilson-line torus divided by ℤ₂. No Ward identity or D-brane tension enters. The integral over the fundamental domain is 16π for iiii (10 digits) and 0 for iijj. The formula holds with ratio 1.0000000000 for d = 4..9. An error in the ℤ₂ (item 4) would give a factor 2.

**Fixed points (A).** Strings from a sheet to its own image are charged under i only, so they enter F_iiii and not F_iijj.

**Part 4 (A).**
- *Positivity:* follows from a dispersion relation if A/s² → 0. That growth is an input.
- *Superharmonicity:* the point charges have the right sign, also for d = 8, 9. For k ≥ 2, F ≥ 0 removes the need for "no other singularity" at isolated points.
- *Parabolicity:* a finite cover is T^m × ℝ^n; average over T^m, then use Liouville for n ≤ 2.
- *Counterexamples with 16 supercharges:* none. Little strings on tori keep four non-compact scalars, (2,0) on T² five, d = 7 three (saturated).
- *Content:* for d = 8, 9 it says that Yang-Mills theory cannot be valid on all of 𝓜. Close to folklore on codimension ≤ 2.

**Sixteen supercharges are essential.** Little strings with eight supercharges on T² or T³ have compact Coulomb branches without gravity (Intriligator, [hep-th/9909219](https://arxiv.org/abs/hep-th/9909219), Q). Cite this.

## 4. Novelty

Neither the direction from compactness to gravity nor a formula relating κ², a, e and V' was found. Close:
- 1503.02077, harmonicity on ℝ⁵ × S¹;
- 1508.07305, graviton exchange drops out at infinite volume;
- 2110.10157, the opposite direction;
- [2506.03253](https://arxiv.org/abs/2506.03253), Laplace equations for Wilson coefficients (abstract only).

## 5. Rating

| | Rating |
|---|---|
| Theorem NN as written | 4.5 |
| NN with the repairs | **5** |
| Chain with NN | **5.5** |

NN removes the string trees of JJ, and M5 in d = 4. But its ingredients are known and compactness (G2) is assumed.

To raise it:
1. Derive compactness, or a bound on V', from low-energy data (6 to 6.5).
2. Prove the Ward identity with the dilaton in d = 4..9 (5.5).
3. Find what replaces it with eight supercharges, given the counterexamples (6 or more).
