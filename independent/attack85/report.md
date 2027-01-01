# Attack on Theorem MM (`tendim/SLIDE.md`, "Without string trees")

Check: `python -B check.py` (9 s). **(C)** computed, **(A)** argued, **(Q)** quoted.

**Result.** No fatal error. MM is correct but says little: its main assumption fails where it matters, and its last sentence is imprecise about strings. Section 3 proposes, unreviewed, a better theorem without either.

## 1. Verdicts

| Point | Verdict | Reason |
|---|---|---|
| ⟨c⟩ finite, independent of Λ | survives | I3 allows at most 1/P², integrable for d ≥ 5; c belongs to the full theory |
| γ > 0, scaling m^(d−8) | survives (C) | all d = 5..9 |
| Averaged partial waves, sheet i → j | survives (C, A) | elastic process i j → i j, so squares |
| Order g⁴ with infinitely many W's | repairable | only the limit g → 0 at fixed Λ, V' |
| Images | survives (A), sum repairable (C) | give masses and charges, not production rates; boundary terms missing |
| "Produced as in Yang-Mills theory" | survives as an assumption, nearly empty | unnatural for heavy images |
| "Something must soften the W bosons" | repairable | imprecise: string sectors keep the full strength at P = 0 (C) and lose it only at P > 0 |

## 2. Lines that fail, and repairs

**"const(d, C)".** With c_W = g⁴Γ(4 − d/2)(4π)^(−d/2) m^(d−8) for one whole multiplet at P = 0, my cut reproduces this for d = 4..7 (C; within 1% at C = 10⁵). The window gives γ_d(3) = 7.0e-4, 1.3e-4, 2.3e-5, 4.0e-6, 6.8e-7 for d = 5..9. With ⟨1⟩ = 1:

Λ² ≤ 2V'⟨c⟩ / (s_k γ_d(C) g⁴) · (1 + O(D/Λ)), where D is the diameter in mass units.

**"The number of images ... is s_k m^(k−1)dm/V'".** Only asymptotic. Repair: between Λ/2 and Λ there are at least v_k[(Λ − D)^k − (Λ/2 + D)^k]/V' images. That suffices for Λ > 8D. In practice the error is 7% already at Λ = 2 torus sides (C, d = 7).

**"Assume ... M4".** For d = 8, 9 a single W that is Yang-Mills-like at all energies already violates I2.

**Perturbation theory.** Order-g⁴ unitarity at energy ~Λ needs g²Λ^(d−4) ≪ 1. State MM for c₄ = lim c/g⁴.

**Is c known?** No. MM relates a low-energy coefficient to Λ; its content is "Λ = ∞ is impossible". One W gives ⟨c⟩ ≳ γ_d g⁴m₀^(d−8), m₀ the lightest mass.

**Is the assumption natural?** Monodromy fixes an image's mass, charge and low-energy coupling, not its form factor at energy 2m. Far above the scale where the d-dimensional theory is trusted, nobody expects it, except in ten-dimensional Yang-Mills theory on a torus, whose known divergence this is.

**String theory.** K₀G_k(ℓ; 0) equals c_W exactly for d = 4..7, at every separation; α' cancels (C). So each image, summed over its tower, keeps the Yang-Mills value at P = 0. Only production of the lightest pair is softened (A). At P > 0 images heavier than T/P drop out like e^(−mP/T), T = 1/(2πα'), where Yang-Mills W's would not. This gives the graviton pole. So MM allows Λ ~ T/λ₀, far above the string scale.

## 3. A stronger statement (argued, unreviewed)

**MM′.** *Let 4 ≤ d ≤ 9, 16 supercharges, 𝓜 as in M3 with finite volume, all states charged under both sheets massive at generic y, and a point where sheets i, j meet with Yang-Mills theory at low energy. Then at order g⁴ there are massless neutral states other than vector multiplets. If they are particles, they form the gravity multiplet.*

1. Without such states the low-energy theory is local, and c(P → 0) = f(y), the coefficient of F_i²F_j².
2. Sixteen supercharges force Δf = 0 away from points with massless charged states. (Q, text read through a summary: [1503.02077](https://arxiv.org/abs/1503.02077), one relative multiplet, moduli space ℝ⁵ × S¹. Several sheets: A.)
3. Near a meeting point f = c_W, with flux −4π^(5−d)2^(−d)g⁴ in every d. Images have the same sign. For d ≤ 8 no singular point has the other sign, since f ≥ 0. For d = 9 assume that the light states there are vector multiplets.
4. On a compact space the total flux vanishes.

*Not needed:* string trees, Λ, the window, M5.

*Consistency.*
- For ten-dimensional Yang-Mills theory on a torus, the regulated sum has Δf = +4π^(k/2)/V' (in units of its prefactor) instead of 0 (C). So it violates the supersymmetry condition (the ten-dimensional anomaly? A).
- Strings: κ_d² = 4π^(5−d)2^(−d) g⁴T²/V', the same flux times T². MM′ does not fix T, so it gives no numerical bound.

*To check:* step 2 for several sheets, gapless sectors without particles, reflection points.

## 4. Known theories

| Theory | Compact scalars | Outcome (A) |
|---|---|---|
| (2,0) on a circle, on T² | none, one of six | image sum converges |
| Little strings, also on tori | at most k − 4 for (1,1) | converges |
| Yang-Mills in D dimensions on a torus | D − d | converges for D ≤ 7, log for 8, linear for 9, quadratic for 10 |
| Deconstruction | effectively compact | finitely many W's, changed masses, fewer supercharges |

[2110.10157](https://arxiv.org/abs/2110.10157) goes from gravity to compactness. Neither forces growing spin.

## 5. Novelty and rating

Four generic searches found neither MM nor MM′. Closest: a unitarity bound on the number of Kaluza-Klein levels ([hep-ph/0302263](https://arxiv.org/abs/hep-ph/0302263)), 1503.02077. MM′ is close to standard charge cancellation on compact spaces; experts may call it known.

| | Rating |
|---|---|
| MM alone | **2** (2.5 with repairs) |
| JJ with MM | **3.5** |
| Whole chain | **5.5**, unchanged |

MM′ would raise JJ to 4.5 or 5 and perhaps the chain to 6, but only if it survives a hostile review. To go higher: derive T or the spin-2 tower from supersymmetry at finite P, or use eight supercharges.
