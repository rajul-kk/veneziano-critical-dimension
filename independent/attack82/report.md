# Hostile review of Theorem JJ

Text judged and quoted: `SLIDE_as_reviewed.md`. Numbers from `check.py` (6 seconds). "Computed" means checked there or by hand algebra; "argued" means reasoning without a full proof.

## Verdict

The core idea survives: closed paths in the space of positions give image strings, and images on a finite space give 1/P². Two steps fail as written. Part 1 is false and leaves out the known consistent string examples. The four-dimensional existence proof uses an assumption that fails in ordinary string theory. For 5 ≤ d ≤ 9 the theorem is sound after small repairs, and its bound can be doubled.

| Point | Verdict |
|---|---|
| 1. Flatness | survives at leading order in g only |
| 1. No rotations, 𝓜 = ℝ^k/Λ | **false as stated**, repairable (allow y → −y) |
| 2. Trees at y from trees at the origin | repairable (M1 must include any number of scalars) |
| 2. Monodromy, distinct towers, same couplings | survives |
| 2. M3 assumes the conclusion | not circular, but close to "D-branes on a torus" |
| 3. Share ½, order of sum and limit, averaging for d ≥ 5 | survives; ½ can become 1 |
| 3. Polarisations not orthogonal to y + λ | repairable |
| 3. Existence in d = 4 | **fatal as argued**; needs a new hypothesis |
| 4. m_max, covering bound, 3/(8π⁴) | survives, under completeness |
| 5. Infinite volume gives κ² = 0 | survives; it contradicts the d = 4 argument |
| "Gravity if and only if" with 2110.10157 | wrong use of the paper |

## 1. The space of positions

**The line that fails:** "the supercharges transform under these rotations, and all 16 are kept. So the group ... acts by translations." The map that reverses scalars, gluon and gluino of a sheet together commutes with all supercharges. It is charge conjugation, not an R-rotation. Computed: the maps of the 8 + 8 multiplet that commute with the supercharges are exactly multiples of the identity, so ±1 for real fields. The correct statement is 𝓜 = ℝ^k/Γ with Γ made of translations and possibly reflections y → v − y.

This matters. On a compact space the sheets' charge must be cancelled, and the standard supersymmetric way is by orientifolds, where 𝓜 = T^k/ℤ₂. The cross-check "D3-branes on a six-torus" is not a consistent theory by itself. So the known consistent examples fall outside Part 1.

*Repair (computed).* A reflected path turns charges (+1, −1) into (−1, −1), with offset −y_i − y_j + λ. The loop has two vertices on each sheet, so these towers add with the same sign. The two sets together have density 1/Vol(𝓜) (checked for k = 1, 2, 3). Every formula with V = Vol(𝓜) survives. Counting translations only would lose a factor 2.

*Other points (argued).* Exact flatness is a theorem without gravity. With gravity, vector-multiplet scalars live in a curved coset, so flatness holds at leading order in g at fixed lengths. That is enough at order g⁴, but it must be said, since the conclusion is gravity. A dilaton gradient from local tadpoles is also of higher order at fixed size. One sheet can be moved separately at generic positions.

## 2. The images

*Trees.* A commuting scalar background shifts the internal momentum linearly. It is a sum over zero-momentum scalar insertions, so trees with **any number** of scalars and two tower strings are needed. If M1 means the reduction of Theorem 43, residues supply this for all tower strings. If it means the four-point trees of J0 in NINE.md, it does not follow. State the first.

*Monodromy.* Correct. Mass and couplings are carried along the path. At the end the vacuum is the same and the offset is different, so for generic y the state is a different one. The towers do not mix under gluon emission, because they do not along the path.

*Is M3 the conclusion?* No. Closed paths returning to the same physics is close to the definition of a space of vacua. The strong input is finite volume. But M1 + M3 + finite volume says "D-branes on T^k or a reflection quotient" in field-theory words, and the image strings are Taylor's construction ([hep-th/9611042](https://arxiv.org/abs/hep-th/9611042)) read backwards.

*Search for a counterexample (argued).* None found.
- Little strings: some scalars stay non-compact, and there are no weakly coupled string trees.
- Non-commutative open strings: extra phases and broken Lorentz invariance, excluded by M1.
- Large N: the order g⁴ used here has no factor N.
- Ten-dimensional Yang-Mills on T⁶: the W images make the t² coefficient diverge at every P, so growth fails, as the note says.
- α' → 0 at fixed g and W masses: κ₄² ∝ 1/α'² grows, so gravity does not decouple.

## 3. The pole

*d ≥ 5.* Any finite set of images gives a lower bound, and all terms are positive, so no exchange of limits is needed. The weight P^{d−3} is right: averages are positive for all partial waves tested in d = 5 to 9 (computed). Ramond-Ramond fields and scalars have spin at most 1 after reduction and cannot give t².

*Polarisations.* **The line that fails:** "By the Lemma tower λ contributes K₀ f G_k." On a full lattice, a and b cannot be orthogonal to every y + λ. For bosons alone the scalar vertices then add terms with a·(y + λ). By the closed-channel form factor these are of relative order α'/ℓ² and vanish at zero internal momentum, so the leading pole is unchanged (argued).

*Better repair.* M2 already keeps 16 supercharges, so the superpartners of the tower must be present, with couplings fixed by supersymmetry. In the full multiplet, traces with fewer than four spin operators cancel (computed), so terms with a·(y + λ) drop out. The share is 1 for every ℓ. This gives **κ_d² ≥ K₀/V for 5 ≤ d ≤ 9**, twice the stated bound and equal to the string value.

## 4. Four dimensions

**The line that fails:** "suppose there is no massless spin-2 pole. Then I2 holds at P = 0", which is the clause in M4.

- *It proves too much.* Take D3-branes with only r of six directions compact. The sum Σ|λ|⁻⁴ already diverges for r = 4 and 5. The argument then gives a massless graviton, while Part 5 gives κ² = 0. Computed: for r = 5, c grows like 1/P and P²c → 0; for r = 4 it grows like a logarithm. M4 is false there, and SHEET.md says so itself: growth at P = 0 fails "with two or fewer open transverse directions". So a softer singularity evades the argument.
- *A cleaner evasion.* Positivity allows other states whose total contribution, together with the images, is constant in impact parameter. Then c = 0 for all P > 0 and is infinite only at P = 0. There is no pole and no violation of positivity.
- FORCE.md records that an earlier review removed a similar clause from Theorem I.

*Smallest repair.* Let c̃(b) be c in impact parameter. Assume that the other states' contribution does not increase with b at large b, a locality condition that the images themselves satisfy. Then −b ∂_b c̃ ≥ (K₀/V)/2π at large b. With I3 this gives both existence and **κ₄² ≥ K₀/V without completeness** (argued). It excludes both evasions. Positivity alone cannot bound the strength. Without the new hypothesis, claim d = 4 only for the case of known towers.

## 5. Parts 4 and 5

2πα'm_max is the diameter of 𝓜. Finite diameter gives compactness, and the covering bound holds also with reflections. The constant 3/(8π⁴) is right (computed). For d ≥ 5 the same step gives κ_d² ≥ K₀/(v_k(2πα'm_max)^k) without completeness. This should be stated. Part 5 is right.

## 6. Prior work

- [2110.10157](https://arxiv.org/abs/2110.10157) (Section 2 read) assumes black-hole entropy bounds and p-branes with **p < d − 2**. It then uses (d − 5)-branes with 8 supercharges. The sheets here fill spacetime, p = d − 1, and are excluded there. For 16 bulk supercharges in nine dimensions it finds S¹/ℤ₂, not S¹, which agrees with section 1 above. "Gravity exists if and only if" must go. Part 5 gives the other direction only under completeness.
- Not cited: Vafa, [hep-th/0509212](https://arxiv.org/abs/hep-th/0509212), links finite scalar-space volume to a finite Newton constant. Also [hep-th/0605264](https://arxiv.org/abs/hep-th/0605264), [2412.03640](https://arxiv.org/abs/2412.03640), and the matrix-theory literature on T⁶, where gravity is said not to decouple. These were seen as search extracts only.
- A derivation of gravity from a compact space of positions by unitarity was not found. The search was short and does not prove novelty.

## 7. What would make it strong

1. Prove the impact-parameter condition from unitarity and locality. Four dimensions would then rest on no completeness assumption.
2. Weaken M1. Use only the W bosons, which supersymmetry fixes: their images already make the t² coefficient diverge. A theorem without string trees, "a finite space of positions is impossible in field theory alone", would be new.
3. Replace M3 by "W masses are bounded". That is the physical statement.

## Rating

Theorem JJ: 3.5 as written, 4 to 4.5 with the repairs. The chain stays at **5.5**: the result closes the gap S1 of STRETCH.md neatly, but the inputs still describe D-branes on a compact space, and the answer is known there. Item 1 could bring the chain to about 6; item 2 could bring 6 to 6.5.
