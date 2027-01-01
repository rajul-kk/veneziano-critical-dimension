# Hostile review of Theorem II at d = 4

Checks: `python -B -X utf8 check.py` (45 seconds). **[C]** computed here, **[A]** argued by hand here.

**Verdict.** Theorem II holds at d = 4 after one repair. Step 3 fails as written: "putting n = 0" uses an equation that was never derived at n = 0. A different bracket closes the gap and does not need S₀ = 0. It also works for every n ≥ 2. The unchecked claim of step 8 on the zero modes is correct; the full proof is below. No fatal error found.

| Step | Verdict | Remark |
|---|---|---|
| 1 Oscillators | survives | null v ∥ w is enough at n = 2 |
| 2 Lorentz argument | survives | no unknown term is left |
| 3 S = 0 | **repairable** | wrong line; new proof below |
| 3 c = 4, level of so(2) | survives | both fixed by brackets with v ⊥ w |
| 4 Weight of X | survives | – |
| 5 U = 0 | survives | one missing reason |
| 6 so(8) | survives | – |
| 7 Energy | survives | – |
| 8 Zero modes and spin | survives | proof written out below |
| Infrared | survives for trees | wording |
| HH | survives | more assumptions than the text shows |

## Step 2

The antisymmetric part of [K(v), K(w)] is [Λ_v, [A, K(w)]] − (v ↔ w). The dropped term [A, [Λ_v, [Λ_w, A]]] is symmetric because the full null rotations commute. [A, K(w)] is known, since R commutes with A. The merging formula is covariant under the same rotations, so it is also right for the antisymmetric labels; only v·w stays open [A]. On the string all 256 pairs of 8 × 2 labels agree to 1e-14 [C]. That tests the formula, not the unknown leg.

## Step 3

**Failing line:** "A soft gluon has no symmetric coupling, so S_0 = 0. Putting n = 0 gives γ = 0."

R_n = nS_n and R₀ = 0 hold for any S₀. The bracket with n = 0 reads 0 = 0. Example: let J and S be the currents of an affine su(2), R_n = nS_n. Then R₀ = 0 and [J_m, S_n] = γ_M − nβ_M with β = 0, but γ = S ≠ 0. The soft limit does give something at **M = 0**: the merged gluon has momentum m(v − w), and gauge invariance gives γ₀ = 0. That is another statement than γ_M = 0.

**Repair** [A], coefficients [C]. Use the label 1 (the unit matrix of the n directions) in place of the second symmetric label. At fixed M the n³ coefficients are:

| Bracket | n³ coefficient |
|---|---|
| [R_m(ε), R_n(T')] | proportional to s + ½D |
| [R_m(1), R_n(T')] | D − 2s |

- R_m(1) and R_n(T') are local, also with R₀(T') = 0. By Dong's lemma both coefficients are local, so s and D are local.
- Then [s_m, s_n] is a polynomial in m at fixed M, and Theorem F runs as before. For n = 2, {T', T''} is a multiple of 1 and [T', T''] a multiple of ε. So the trace of E and C' vanish, all S commute, S is normal and nilpotent, and S = 0.
- D = 0 on traceless labels follows afterwards.

No uniformity of a soft limit in the legs is needed. What is needed is Y4: the polynomial in step 3 of TWOLEGS.md has degree one for each pair of legs. The su(2) example fails here: it would need [L_m, S_n] ∝ (m² + n²)S_M/M, which is not local.

**c and the level.** For v ⊥ w:
- [R_m(v⊗v), R_n(w⊗w)] = (m − n)L + constant gives c = 4.
- [R_m(v⊗w), R_n(w⊗v)] = constant gives the level of J.

Both constants are independent of the leg. The level is not a convention, because [J, X] = ±X fixes the unit of charge.

## Steps 4 to 7

- *Step 5.* With w ⊥ v the double brackets depend only on the sum of the modes, so U commutes with X^{cw}. At n = 2 one v reaches only one w. The missing reason: U^{ab} does not depend on v, because the contact term is (v·w)D(a, b) and L does not depend on v. Taking v along each axis then reaches all twelve X.
- *Step 6.* 1 + 12 + 15 = 28 currents close. Signs come from the brackets, and positive norm excludes so(2,6). X = 0 is impossible, since [X, X] = J has level 1. so(8) is simple, so one level fixes all, and u = 0.

## Step 8

**Zero modes** [A], ingredients [C]. Let p, p̄ = u ± iw, m ≠ 0.
1. Symmetry with label p says that Λ'(p) commutes with T_m = ½R_m(p⊗p̄), because R_m(p⊗p) = 0. Likewise Λ'(p̄) commutes with T̄_m = ½R_m(p̄⊗p).
2. [T_m, X_l^{ap̄}] = (m − l)X_{m+l}^{ap̄}, and the same for T̄ and X^{ap} [C]. T_m − T̄_m = κmJ_m, κ ≠ 0.
3. Let Y_l = [Λ'(p), X_l^{ap̄}] and Y'_l = [Λ'(p̄), X_l^{ap}]. Then Y_l = Y'_l for l ≠ 0. Put Z = Y₀ − Y'₀.
4. So [T_m, Y_l] = (m − l)Y_{m+l}, and the same with T̄ and Y'. Subtract, for m, l ≠ 0: **[J_m, Y_l] = (2/κ)Z δ_{m+l}**.
5. Take the bracket of this with T_k for m + l + k = 0, all of m, l, k ≠ 0. The left side is zero. The right side is −m[J_{m+k}, Y_l] + (k − l)[J_m, Y_{k+l}] = (2/κ)(−m + k − l)Z = (4k/κ)Z. So Z = 0. ∎

**Lorentz closure.** On the string with internal momentum q, [Λ₁, Λ₂] = −2α'M²S₁₂ holds on sampled states up to level 2 to 1e-15. Without the term q^aX₀^{au} it fails by order one [C]. So the zero mode matters.

**Known solutions.** There are eight per spinor field (one sign of the spinor chirality tested). They satisfy the zero-mode relation, and η₁ ⊥ η₂ with |η₁| = |η₂| [C]. So the two Λ' do not commute, and the third point excludes them. With coefficients that act on the copies, the general argument is needed. It holds: M²Σ and Σ both commute with A₋₁, so Σ = 0. Then Λ'_u + iΛ'_w is normal and nilpotent.

A brute-force solution for the small model so(4) gives no solution on the lowest level except multiples of the unit operator [C]. Twelve large charge sectors were left out at the last truncation; at the one before, only the unit operator was seen in sectors of that type. The same search was not done for so(8).

## Infrared

Trees are rational or meromorphic functions, so the infrared problems of d = 4 (loops, no charged asymptotic states) do not enter [A]. The frame 2α'p·q = 1 exists for every p ≠ 0. For v ∥ w all gluon momenta share one spinor; the three-gluon amplitude is then nonzero for complex momenta. Say once that the "strings" are poles of planar trees, with finitely many below each mass.

## What Theorem HH now assumes

1. Two parallel sheets in flat d = 4, same α' and g, each with maximally supersymmetric gluons and six real massless scalars.
2. Exchange relations for two gluons or scalars next to **any** open string between the sheets, massive ones included.
3. The same phases for scalars (no twist).
4. Simple planar poles, Yang-Mills three-point amplitudes, gauge and Poincaré invariance.
5. Positive norm, energy bounded below, finitely many states per mass.
6. Growth bound Y4 for all these legs.
7. Mirror rule between the two sheets.
8. As many bosonic as fermionic towers at each mass.
9. Nothing else at order g⁴ (S2); the set-up of Theorem I with z₁, z₂ = −ηP⁴.
10. All strings between the sheets are massive.
11. For the reading as a particle: c(P) is a convergent integral over exchanged masses.

**Is the mirror rule natural?** For parallel sheets that can be moved together, yes: the stripped trees should not know which stack a gluon belongs to. For two unrelated stacks it is an extra assumption about their relative orientation. Theorem II applied at each edge gives two algebras on the same states, with the same Λ and M². This may force the rule up to a rotation of the scalars. Nobody has shown it.

## Less than exchange relations for all legs?

Not from d = 4 alone. Theorem V of EXCHANGE.md starts from the gluon and reaches only strings made by scattering off gluons. A stretched string needs its own starting point: one string per sector for which the relation is known. For the sector v on the Coulomb branch, soft scalars could move q away from 0 and carry the relation along, if trees are analytic in the scalar values. That is a possible theorem. The sectors o, s, c are never reached this way. For them one needs the crossing-time condition for each leg, or an equivalent.

## Rating

- **Theorem II with d = 4: 4.** The case is clean now, but the answer is the expected one.
- **HH with it: 3.5.** S1 became more natural; S2 and the mirror rule remain.
- **Whole chain: 5.5, unchanged.**
