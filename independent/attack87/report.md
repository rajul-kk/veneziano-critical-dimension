# Attack on Theorem OO (`tendim/GAUSS.md`)

Check: `python -B -X utf8 check.py` (7 s). **(C)** computed, **(A)** argued, **(Q)** quoted.

**Result.** The mechanism survives, with a new string test. Three things fail as written: the threshold 1/36 for k ≤ 4, the case of a tree-type F⁴ term in d ≥ 5, and "compact" beyond leading order. All are repairable, and the first repair gives a sharper theorem.

## 1. Verdicts

| Item | Verdict |
|---|---|
| Sign, bound 9, sphere average, 4√(kη)/κ, covering space | survive at leading order (C, A) |
| Threshold η < 1/36 | **fails for k ≤ 4**, repairable (C) |
| Curvature, varying a | repairable, exactly (C, A) |
| Dilaton, d ≥ 5 | **gap**, repairable (A) |
| "So 𝓜 is compact" | repairable: leading order only, and needs "one meeting point" (A) |
| d = 4 constant, graviton pole | survive (A) |
| Which vector is sheet i | survives: parallel transport along the leaf defines it (A) |
| Hypothesis as "locality" | not circular, but **mislabelled**; repair: call it weak mixing, η ~ κ²D² (A) |
| Other string vacua | no counterexample: SO(32) on a circle (C); cusps, branes with κ = 0 (A). Not examined: CHL, orientifolds, localised gravity, d = 4 axio-dilaton |
| "If and only if" | survives with G2 and G4 stated (A) |

## 2. Lines that fail

**"with η < 1/36".** The proof holds a fixed, but Δa = κ²(30 − 5k)a. For k = 1, a ∝ e^{5κφ} with F_iijj = a/64 solves both equations on the whole line, with a > 0 and η = 1/64. For general k the solution is F_iijj = a/(8(9 − k)).
Heterotic SO(32) on a circle realises this (C). Move along the radius (graviphoton direction u). At a special Wilson line F_uujj/8F_uuuu = 1/64 all the way into the cusp. So the argument is false for η\* ≤ η < 1/36. Only G3 distinguishes u from a sheet, and the proof does not use that. The file's caveat that constants hold "only to leading order in η" is right, but then 1/36 should not be stated.

**"complete", "compact".** Moving sheet i alone by parallel transport sweeps out a totally geodesic H^k of curvature −κ². The torus of Wilson lines is flat but not geodesic. On the circle the geodesic is a semicircle that leaves the torus after κφ ~ 1, and generic ones do not close. So a closed 𝓜 is meaningful only for κD ≪ 1.

**Tree term.** OO does not list G4. If F contains c δ_(ab δ_cd), then ΔF_iijj = κ²[a/4 + (12 − 3k)F_iijj − (6 − k)c]. With c = a/(4(6 − k)) and F_iijj = 0 the right side vanishes: η = 0 and nothing closes. For k = 4 this solves both leaf equations. *Repair:* impose the hypothesis on the part without c: a₁ = a − 8c > 0 and |F_iijj − c/3| ≤ ηa₁.

## 3. Repaired theorem (A; needs its own review)

*Let both equations hold on H^k, with a > 0 and |F_iijj| ≤ ηa on a ball. If **η < η\* = 1/(8(9 − k))**, the radius of the ball is bounded. If the ball contains no meeting with a third sheet, the bound is the R with*

A_μ(R)/A_λ(R) = (η\* − η)/(η\* + η), λ = 30 − 5k, μ = 12 − 3k,

*where ΔA_ν = κ²νA_ν is radial with A_ν(0) = 1. For small η, R → 4√(kη)/κ. For k = 1 the ratio is cosh 3κR / cosh 5κR.*

*Proof.* Sphere averages commute with Δ. So ā = a(0)A_λ and F̄ = η\*ā + (F(0) − η\*a(0))A_μ, with F(0) ≥ −ηa(0). Hence F̄ > ηā beyond R. The solution in section 2 shows that η\* is optimal.
Third sheets add positive point charges to a. Then F ≥ 0 at the centre gives F̄/ā ≥ η\*(1 − A_μ/A_λ), and F < 0 on a large ball is excluded by its first Dirichlet eigenvalue, as 1/(4η\*) − μ > (k − 1)²/4 (C). ∎

Compactness also needs "one meeting point". Otherwise 𝓜 could be ℝ^k with a lattice of them.

## 4. String tests (C)

Heterotic SO(32) on a circle, one loop, up to terms exponentially small in R².

- The iijj equation holds on the u leaf and on the curved sheet leaf: ratio 1.00000000. On the sheet leaf the iiii equation fixed one relative sign, so only iijj is a test. The 1/64 follows from the equation once the R⁻³ term vanishes.
- For A_j = 0:

| R | η | κ·radius | bound | ratio |
|---|---|---|---|---|
| 3 | 1.2·10⁻³ | 0.1179 | 0.1401 | 1.189 |
| 100 | 1.0·10⁻⁶ | 0.00354 | 0.00408 | 1.155 |

- *Cusps.* Narain space is non-compact, but for generic Wilson lines |F_uujj|/a grows as R², so the hypothesis fails there.
- *Non-compact D-brane, NS5 and M5 spaces* have κ = 0. Complete flat spaces of finite volume are compact. (A)

## 5. Other points (A)

- *Graviton pole.* The constant after the pole is unambiguous for d ≥ 5. In d = 4 loops give κ⁴ log, which must be ≪ ηa.
- *Hypothesis.* It is a statement about an amplitude. But for compact 𝓜, η ~ κ²D², so given the equation it nearly amounts to "small in Planck units". Locality does not fix the constant part of F_iijj.

## 6. Novelty

- 2110.10157 (Q) gets compactness from black-hole entropy, for p-branes with p < d − 2. Space-filling sheets are not covered, so OO is complementary.
- 2506.03253 and 2607.20603 (abstracts): Laplacians, not compactness. No derivation from the F⁴ equation found (short searches).

## 7. Rating

OO as written **4.5**, repaired **5.5**. NN + OO as written **5**, repaired **5.5**. Whole chain **5.5**, or 6 if section 3 survives its own attack.

To raise it: derive the bound on F_iijj from dispersion relations (6.5 to 7); prove the equation with the dilaton in d = 8, 9; replace "one meeting point" by an argument; find an eight-supercharge version.
