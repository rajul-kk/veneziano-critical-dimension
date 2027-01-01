# Attack on the sharp Theorem OO (`tendim/GAUSS.md`)

Check: `python -B -X utf8 check.py` (30 s). **(C)** computed, **(A)** argued, **(Q)** quoted.

**Result.** The bound on the ball and its proof survive (d = 4 needs a condition). The radius can be improved to the exact one. The conclusions in words are overstated: E8×E8 has sheets that never meet, and the bold sentence is circular. Nothing fatal.

## 1. Verdicts

| Item | Verdict |
|---|---|
| 1. Leaf equations, μ, λ, D² = Laplacian/4 | survive, all k (C); curvature −κ² (Q, A) |
| 2. Steps 1 to 4, R₁ + R₂, η₀ | survive (C, A); η₀ realised in strings only for k = 1 |
| 2. Radius | survives, improvable (C) |
| 3. Signs of charges | survive (A) |
| 4. Term c | repairable (A) |
| 4. d = 4 constant | **wrong sign for step 2**, repairable (C, A) |
| 5. "Cannot be kept apart" | **overstated**, repairable (C) |
| 5. "𝓜 is compact" | repairable (A) |
| 5. Bold if-and-only-if | **circular**, repairable (A) |
| 5. η ~ κ²D²/e² | **false in general**, repairable (C) |
| 6. Deriving η | not from two-sheet positivity (C, A) |

## 2. What survives

- *Equations.* Under boosts of each charge (Q_i, p_R), the Laplacian of the lattice integrand equals the right side plus a total derivative on the fundamental domain, for symbolic k. Commutators of boosts rotate only right-movers, so transported indices have no holonomy.
- *Step 1.* Near a third sheet F_iijj → −∞ for k ≥ 4, but −F_iijj stays a supersolution.
- *Step 2.* It needs A_μ > 0, so μ ≥ −(k − 1)²/4: −3 against −4, −6 against −6.25.
- *Signs.* A W boson gives Q_i⁴ or Q_i²Q_j² times a positive function. A negative charge needs massless charged gravitini, excluded in flat space. O⁻ planes give zero, Sp images a positive charge.

**Exact radius.** Averages about the *original* centre obey the same constraints, so no shift is needed and the best radius is a radial linear program. For small η, in units √η/κ:

| k | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| best | 4.00 | 5.73 | 7.27 | 8.70 | 10.08 | 11.41 |
| R₁ + R₂ | 5.97 | 8.81 | 11.18 | 13.32 | 15.31 | 17.20 |

An explicit solution attains the first row (third-sheet charges smeared).

## 3. Lines that fail

**"two sheets cannot be kept apart".** Take i, j in different E8 factors, with zero Wilson line for j. A root charged under j has a part of norm 2 that the leaf cannot change. So *no meeting exists at any distance, for every k*. On a large torus

F_iijj/a = −cosh²(κr)/48,

confirmed by the lattice integral (k = 4, torus radius 12: 48F/a = −0.987 and −1.276, against −1 and −1.286). Only the other alternative occurs, with F_iijj *negative*:

| k | η | κr where \|F_iijj\| = ηa | κ(R₁ + R₂) |
|---|---|---|---|
| 4 | 0.0229 | 0.31 | 3.09 |
| 5 | 0.0260 | 0.48 | 3.18 |
| 6 | 0.0313 | 0.66 | 3.50 |

This is a special position of j. With A_j = 0.05, winding roots are reachable, the nearest found at κr = 1.9 (radius 3) and 3.2 (radius 12).
For SO(32) on a circle (A_i = 1/2, A_j = 0) a meeting lies at κL = 0.1184 (R = 3) and 0.00354 (R = 100). With η = κ²L²/12 (A), (R₁ + R₂)/L = 1.78 and 1.72.
*Repair:* "they meet or mix strongly".

**"in a compact space η ~ κ²D²/e²".** In the E8 example η = 1/48 however small the torus is in Planck units.

**"𝓜 is closed if and only if ...".** G4 contains the diameter D, so assuming G1 to G4 assumes compactness. *Repair:* for closure replace G4 by |F_iijj| ≤ ηa, η → 0; keep G4 for the converse.

**"if there is one such place and it is a meeting".** The strongly mixed set can be unbounded: on ℝ^k with one charge, F_iijj grows as κ²ar²/(8k). *Repair:* "if |F_iijj| ≤ ηa outside a bounded neighbourhood of one meeting, 𝓜 is bounded".

**"the constant from supergravity loops is neglected".** At k = 6 it adds +S and +40S to the two equations. The second breaks the monotonicity of ā/A_λ. *Repair:* require 40Sη ≪ κ²a.

**Tree term.** The hypothesis concerns a − 8c > 0, not the physical a. A pure tree term has F_iijj/a = 1/24 ≥ η₀, so OO is empty for the physical a at weak heterotic coupling. In d = 4 the equations do not fix c; say "for some c".

## 4. Can η be derived?

Without the graviton pole, positivity gives 0 ≤ F_iijj ≤ √(F_iiii F_jjjj). For equal sheets η ≤ 1/8, above η₀ for all k. The extremal solution F_iiii : F_iijj : F_jjjj = 9 − k : 1 : 3/(7 − k) obeys it, so these bounds cannot close the space. The E8 value −a/48 (without the tree part) shows that F_iijj ≥ 0 fails with gravity, so R₁ cannot simply be dropped.

## 5. Rating

| | As written | Repaired |
|---|---|---|
| Sharp OO | 4.5 (correct bound, overstated words) | 5 |
| NN + OO | 5 | 5.5 |
| Whole chain | 5.5 | 5.5 |

To raise it: derive |F_iijj|/a < η₀ from low-energy principles (6.5 to 7); classify the pairs that never meet; test reduced rank.
