# Hostile review of REGGE.md (Proposition 1, Theorem KK)

"Computed" means `check.py` here (about 30 seconds) or exact algebra. "Argued" means reasoning without full proof.

## Verdict

Theorem KK survives as a conditional theorem. One line of step 5 is false and has a one-line repair. The price is R2: An exact counterexample with only Regge poles shows that it cannot be weakened to "meromorphic in J": its clause that trajectories do not meet does the work of M5.

| Point | Verdict |
|---|---|
| Proposition 1: density, transform, −k/P², I3 | survives |
| Proposition 1: finite energy, mass gap, branch point | repairable wording |
| Step 1, use of I2 | survives, add one sentence |
| Step 2, Landau and domination | survives, constant missing |
| Step 3, weight in d = 4 | survives, script does not test the dangerous region |
| Step 4, images | survives, argued rather than shown |
| Step 5, "r(0) = 0 would make the average bounded" | **false**, repairable |
| Step 6, spin 2 | repairable, one line missing |
| R2 | not circular, but close to M5 in content; motivation wrong |
| R2 weakened to meromorphy | **false** (counterexample) |
| Remark on several trajectories | survives, can be sharpened |

## 1. Proposition 1

*Computed.* With s = u²P²/4 the integral is (1/P²)∫ds ln s (1 − s)e^{−s} = −1/P² exactly. Density and transform are right, and I3 holds.

*Partial waves (argued; tested in section 3).* Put ρ_l at b = (2l+1)/√t'. The difference between Legendre and Bessel functions is a power of 1/t' = e^{−u}, so it only adds terms finite at P = 0.

*Repairs.*
- "Largest range a mass gap allows" is right for the radius, not for the profile. The Gaussian tail gives e^{+u²|P²|/4} for P² < 0, faster than any power of t'. Polynomial growth would forbid it. Use a profile that vanishes beyond b ~ u.
- "Logarithmic branch point, not a pole" is true only at P = 0. For P > 0 the function is entire in x.
- The slower rings do have constant forward weight.

## 2. Theorem KK, step by step

*Step 1.* Im A has no sign at P > 0, so I2 does not give absolute convergence. Closing the contour gives a convergent cut-off integral at x = 0, and partial summation gives analyticity for x > 0. Add this.

*Step 2.* At P = 0 the kernel is fixed and positive, so Landau's lemma applies. The kernel and dz'/dt' change by a bounded factor, because t' ≥ 4m². Write |F(x,P)| ≤ C F(x,0). The scattering 1,4 → 2,3 is elastic (same scalar on each sheet), so positivity is genuine.

*Step 3.* `regge.py` stops at l = 80; at t'/λ² = 10⁴ that is only b = 1.6/λ. *Computed* here up to b = 60/λ: the averages stay positive and fall like about 70/b⁵. The factor (t'/t₀)^{−x} does not depend on P, so the other states stay positive.

*Step 4.* The normalisation is right. With z' ≈ t'², a trajectory 2 − α'P²/2 gives 1/(x + α'P²/2), hence k/(P² + 2x/α'). *Computed:* the image sum reaches 1/V exponentially fast in u. Massive trajectories sit at x = −α'(P² + μ²)/2. Finite V makes 𝓜 compact, so the smallest μ is positive. A small μ shrinks the allowed λ but does not change the limit.

*Step 5.* **The line that fails:** "r(0) = 0 would make the average bounded." Take r = r₁P², 2 − α = aP⁴. Then c = r₁/(aP²) is a simple pole, allowed by I3, and the average grows like (r₁/4a) ln(1/x) (*computed*). 

*Smallest repair.* Compare at P = 0, where no averaging is needed: F(x,0) ≥ F_T(x,0) gives **r(0) ≥ kα'/2 > 0** at once. I3 then forces a non-zero slope, and I2 makes it positive.

*Can F_T be a part of F?* Yes. If a ≠ α'/2 the other states must contain a term that cancels the images' trajectory. Positivity at impact parameter b ~ 1/√x allows this only if r(0)/a ≥ k and **a ≥ α'/2** (argued). "Exactly one trajectory" comes from R2, not from the proof.

*Step 6.* Intercept 2 alone does not fix the residue in z. Add: F converges at P = 0 for x = 2, so the next divided difference is finite there. Hence the residue is linear in z.

## 3. Counterexample with poles only

For u = ln t' ≥ u₀ = 3.42a let the other states contribute

O_u(P) = k [sin(uP)/P − 2a] e^{−auP²}, a > 0.

- *Positive (proved).* The ratio of the first to the second term in b-space increases with b. At b = 0 it is 2zD(z), z² = u/4a, D Dawson's function. This is at least 1 for u ≥ 3.42a. Also tested with real Legendre sums at t' = e¹².
- *Regge form.* F = k/((x + aP²)² + P²) − 2ka/(x + aP²) + entire. It has three trajectories, J = 2 − aP² ± iP and J = 2 − aP². F is meromorphic, real, and analytic in P² away from the poles.
- *Pole.* At x = 0 it is −k/P² + finite.

With a = α'/2, adding the images gives a **finite c: no graviton**. I2, I3, R1 and positivity hold, and M5 fails, as it must. So the remark "the argument fails" becomes "the conclusion fails".

Crossing and factorisation are untested. In the exchange channel the last trajectory has negative residue. Factorisation gives γ_iγ_j, whose sign is not fixed for different sheets, but should be positive for sheets close together. This is the best route to deriving the missing clause.

## 4. R2

- *Circular?* No. But once it is granted, P = 0 gives existence and one average gives the strength.
- *Motivation wrong.* In an unknown theory order g⁴ is a one-loop amplitude with pairs of charged strings. "A tree of closed strings" is open-closed duality, and pairs of charged states can give cuts.
- *String example (argued).* Near J = 2 there is one trajectory, with a discrete set of massive ones below. Pairs of open strings give cuts only at J ≤ 1. Trajectories accumulate only as V → ∞. No fixed pole at J = 2 is possible, by I2. R2 holds.
- *Cheap weakening.* Allow a remainder whose average is o(ln 1/x) and with P² × remainder → 0. This admits two-Reggeon cuts, which behave like ln(x + aP²/2).
- *Several trajectories.* With finite analytic residues and distinct trajectories the remark is right: Σr_i(0)/a_i ≥ k. Zero slopes can be dropped as a hypothesis (argued). They would give a positive-definite function with no P² term, which must be constant. State KK in this form.

## 5. Novelty

Relevant sections read:

- [2007.15009](https://arxiv.org/abs/2007.15009), eq. (3.4): trajectory through 2 gives the pole. So strength = residue/slope is not new.
- [2410.21499](https://arxiv.org/abs/2410.21499), eqs. (3.13)–(3.22): positive functionals and a Tauberian theorem. That is the converse direction.
- [2212.04975](https://arxiv.org/abs/2212.04975), section 5.9, uses non-integer moments of graviton sum rules. **It must be cited** for the variable x.

I did not find the lower bound from a known part of the absorption, or the comparison at x > 0. Short search.

## 6. Rating

- **Theorem KK alone: 3.5.** Correct after repair, but R2 carries most of the content. With the pole-only counterexample and the several-trajectory form: 4.
- **Whole chain with it: 5.5, unchanged.** M1 and M3 still nearly say "D-branes on a torus".

What would raise it: deriving "no meeting with singular residues" from factorisation and positivity in the exchange channel (chain about 6); removing M3 or finite volume as input (6 to 6.5); any version without M1 (higher).
