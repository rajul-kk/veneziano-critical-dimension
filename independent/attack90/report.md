# Attack on Theorem RR and the revised PP and QQ (`tendim/RANK.md`)

Check: `python -B -X utf8 check.py` (seconds). **(C)** computed, **(A)** argued, **(Q)** quoted.

**Result.** The algebra of RR is right and has a two-line proof. But for k ≥ 2 its hypothesis, read literally, is never satisfied; the repair is short. PP survives with small repairs. No counterexample was found.

## 1. Verdicts

| Item | Verdict |
|---|---|
| RR 1, closed loops | **hypothesis empty for k ≥ 2 as written**, repairable (A, C) |
| RR 1, curved leaves | survive: direction i⊗φ up to O(1/radius) on an explicit T² (C) |
| RR 1, reflections, permutations, fixed points | repairable: bounded powers only (A) |
| RR 2, 4, 5 | survive (A, C) |
| RR 3 | repairable: reduced basis (A, C) |
| `partners.py` | right statement, fragile test, replaceable (C) |
| R1 "follows from 16 supercharges" | overstated, repairable (A) |
| R2 | weaker than completeness (A) |
| Counterexamples to RR | none found (A) |
| PP 3, triples, s_i ≥ 0, r ≤ 16 | survive (A, C) |
| PP 3, n_ij symmetric | repairable: densities (A) |
| r + k ≤ 26 − d, "the known bound" | gap repairable; identification overstated (A) |
| QQ | survives on Wilson-line tori, not sharp; otherwise 𝓜 must be specified (A) |

## 2. RR

**Step 1, the main error.** Let 𝓜 be a closed torus in moduli space with tangent i⊗ℝᵏ. Its translations commute, so their images in Γ and the limits N_φ commute. But RR gives [N_a, N_b] = ±(a + m_a)∧(b + m_b) ≠ 0. So for k ≥ 2 no such small 𝓜 exists. RANK.md notes these B-field shifts, but not this consequence.

On an explicit T² the path misses the closed point by 2–3% of the step at radius 10, 0.2–0.3% at radius 100 (C).

*Repair.* Define 𝓜 as T^k/(finite group) modulo the other neutral moduli: for each lattice translation φ some γ in Γ has distance(γp, end of the path) = o(κ|φ|). The proof needs only this, at one point p. Averages in NN and PP then run over the torus with its B-circles, a closed nilmanifold.

*Also (A).*
- State that i turns only by O(κD) along the path.
- "Flat at leading order" alone does not give Bieberbach: nilmanifolds can be almost flat.
- A loop may flip i and ℝᵏ together or permute other sheets, so the conclusion holds for a bounded power of each loop.

**Step 2.** Correct. A power m ≤ C(n + k) multiplies the displacement by at most m. In d = 4 include SL(2).

**Step 3.**
- *Small displacement implies close to 1.* Write γ = e^X h, h compact. The eigenvalues of h are near 1 and h is normal, so h is near 1. Margulis is used correctly (its constant depends on n and k only, n fixed), but discreteness near 1 (Zassenhaus) already suffices.
- *Every φ.* On an anisotropic torus divide by κ|φ_a| for each vector of a reduced basis, not by κD; linear combinations give every φ. Works for radii 10 and 1000 (C).
- *Limit.* The unipotents generate a unipotent group, which preserves a flag. Flags form a compact space, so the limit is jointly nilpotent.

**Steps 4, 5.** Correct line by line, including v^⊥/v and spectators.

*Shorter proof.* A jointly nilpotent algebra lies, after a rotation in K, in the standard n_max. With null vectors e_a = L_a + R_a, its non-compact part contains L_a⊗R_b only for a ≠ b, and s⊗R_a for the n − k spectators s. So i⊗R_a occurs for all a only if i is a spectator, and then N_a = i∧e_a. A_L has no extra components, since an element of n_max is fixed by its non-compact part. Checked for k ≤ 6, n ≤ k + 4 (C). For several sheets at one p this gives **common partners orthogonal to all sheets, and r ≤ n − k**.

**`partners.py`.** For n = k the minimum is non-zero, by the exact check. The printed size means little: with other random combinations it is 0.20 (k = 2) and 3·10⁻⁴ (k = 3), near the assert at 10⁻⁴ (C). Replace the search by the n_max check. The limit 10⁻⁸ for n = k + 1 is harmless.

## 3. Assumptions and novelty

- *R1.* Supersymmetry fixes the local form, also at reduced rank. The global quotient needs a complete moduli space.
- *R2.* It needs a discrete charge lattice that spans, not every site filled.
- *Candidates (A).* E8 boundary, CHL: R1 and R2 hold, n ≥ k + 8, consistent. 7-branes on K3: the position space is a sphere with cone points, but κ²D² ~ g_s, so small means the orientifold limit T²/ℤ₂. M5-branes on T⁵/ℤ₂: tensors in d = 6, outside G1; after a circle R1 holds with n = 21, k = 5. Kaluza-Klein monopoles, NS5-branes: dual frames of the same quotient. There m_a are dual vectors: say "cusp", not "Wilson lines".
- *Trivial?* That short loops of an arithmetic quotient lie near a cusp is standard. Compact and small is close to "decompactifies". What is added is that k directions through one sheet force a maximal null space.
- *Literature.* Cite [2508.18401](https://arxiv.org/abs/2508.18401) (boundaries of symmetric moduli spaces; abstract, Q), [2110.10157](https://arxiv.org/abs/2110.10157) (geometry from brane moduli) and [2210.13471](https://arxiv.org/abs/2210.13471) (heterotic boundaries; extracts, Q). RR was not found in four short searches.

## 4. PP

- *Triples.* Only the zero solution for r ≥ 5. **Average over the positions of all sheets**, so that each F̄_iijj is the same number in every triple.
- *Symmetry.* n_ij counts points on 𝓜_i, n_ji on 𝓜_j; they differ if the volumes do. The density is symmetric. With densities r = 16 − s_i/n is unchanged.
- *r + k ≤ 26 − d.* RR gives partners orthogonal to i only; the joint version closes this. But PP bounds the moving sheets, not n. The known bound concerns the total rank. Write "the same number".
- *Previous report.* Used correctly, except that the list of root systems lost its caveats: equal densities, and simple factors computed only below rank 20. With unequal densities A1+E8 also passes (C); the maximum stays 16 (A).

## 5. QQ

The previous report's repair was adopted, but was incomplete. λ = 30 − 5k belongs to the geodesic leaf; on a flat Wilson-line torus PP part 1 gives 30. As 30 > 30 − 5k, the stated radius is still a valid upper bound there, only not sharp, and d = 4 would work too. For another flat 𝓜 it depends on how 𝓜 bends. *Repair:* state QQ on geodesic balls.

## 6. Ratings

| | As written | Repaired |
|---|---|---|
| RR | 3 | 4.5 |
| PP | 5 | 5.5 |
| NN + OO + PP + QQ + RR | 5.5 | 5.5 |

RR removes the assumed partners from PP. Compact and small remain inputs, and in the ten-dimensional limit 16 is known.

*To raise it:* derive compact and small from low-energy principles (6 to 6.5); bound the total n; obtain the reduced ranks; give an explicit constant in RR.
