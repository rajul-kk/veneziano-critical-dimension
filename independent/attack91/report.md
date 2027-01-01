# Attack on Theorem SS and its Consequence (`tendim/RANK.md`)

Check: `python -B -X utf8 check.py` (about 20 s). **(C)** computed, **(A)** argued, **(Q)** quoted.

**Result.** SS survives with small repairs. The condition on charges in the Consequence can be removed: if one W boson becomes massless anywhere in the moduli space, then n ≤ 26 − d for the total number. Without any W boson nothing is excluded.

## 1. Verdicts

| Item | Verdict |
|---|---|
| SS 1, null space, n ≥ k + 3 | survives, threshold sharp (A) |
| SS 2, integral shifts | survives (A, C) |
| SS 2, finite index | repairable: assume finite volume (A) |
| SS 3, size, direction | survives (C) |
| G4 in the region | repairable: most of it follows (A, C) |
| Consequence as written | conditional, repairable to a theorem (A, C) |
| Rank ≤ 16 for arbitrary charges | **wrong**, counterexamples (C) |
| Rank ≤ 16 for W bosons | **proved** below (A, C) |
| Use of attack90 in RR, PP | correct, small omissions |

## 2. Steps of SS

**Step 1.** Correct, and sharp: U^{k−1} plus x² + y² + z² − 7w² has n = k + 2 and no null space of rank k. For n ≤ k + 2 the bound is trivial.

**Step 2.** Integrality is right. Finite index does *not* follow from completeness: Γ trivial is complete. It follows from **finite volume**: Γ lies in the discrete group O(L), and covolumes divide. Known for Narain and CHL vacua (Q). The conclusion is one standard step away: arithmetic quotients with null vectors have cusps.

**Step 3.** At a generic point, with Wilson lines and B-field on, the displacement is ε(1 + O(ε²)), and the angle to i⊗ℝᵏ is 3.7·10⁻², 3.7·10⁻³, 3.7·10⁻⁴ for ε = 0.1, 0.01, 0.001 (C).

**G4.**
- *Held fixed:* e, κ, dilaton.
- *Masses:* W bosons and Kaluza-Klein states are both of order εe/κ (constant ratio, C). So κ²D²/e² ~ ε² → 0 automatically (A).
- *Validity:* no d-dimensional theory has a cutoff above all W masses, but none is needed. F is a zero-momentum coefficient, its equation holds pointwise, and each source is fixed near the point where one W is massless, far below the next mass. States with winding never become massless there, since roots have bounded norm (A). The averages stay meaningful.
- *Still assumed:* the equation is exact at finite e, and the only singularities come from massless vector multiplets. The constant c must be removed first. In d = 4 the constants S are smaller by ε⁶.

## 3. Consequence: what is true

Let K = Λ^⊥/Λ, positive definite of rank N = n − k. SS holds for *every* rational direction, charged or not. Average over all Wilson lines and B-fields. By polarisation (A)

**x²F̄ = Σ_q w_q (q·x)⁶, w_q ≥ 0,** in all N variables.

Homogeneous solutions with p = 2 − k would need ∂_i∂_j(x²F̄) ∝ δ_ij F̄, which forces F̄ = 0 for N ≥ 2. That components with an index m vanish is taken from the earlier reviews.

**Lemma 1 (no neutral directions).** *Either all w_q = 0, or the q span ℝᴺ.* If x₀ is a direction orthogonal to all q, the right side P depends only on y. Choose complex x₀ with x₀² = −y². Then P(y) = 0 for all y, so every w_q = 0. ∎

**Lemma 2 (reflections).** Where a W boson Q is massless, SU(2) is restored. Its Weyl group acts on L as the reflection in Q, lies in Γ and fixes Λ. So the q form a finite root system and the weights are Weyl-invariant.

**Lemma 3.** *Such a system has rank at most 16.*
- *Sums.* On x² = 0 the P_i(x_i) add up to zero. So each P_i = c(x_i²)³ with one c, and Σt_i must divide cΣt_i³. This allows at most two summands.
- *One component.* Aₙ (n ≥ 2), E6 and E7 fail. E8, F4, G2 pass, the last two for suitable weights. For Bₙ, Cₙ, BCₙ, Dₙ, with weight A on ±e_i and B on ±e_i±e_j, divisibility needs **A = (32 − 2n)B, so n ≤ 16** (A, C).
- *Two components.* Only A1, G2, F4, E8 give c(x²)³ (C). So the rank is at most 16.

Rank 16 leaves only D16 and E8+E8. This replaces PP part 3.

**Lemma 4 (one W is enough).** If Q becomes massless at one point, it does so on the whole connected locus Q_R = 0. The lattice Q^⊥ has signature (n − 1, k). For n ≥ k + 4 step 1 gives a null space Λ in Q^⊥, and at that cusp q ≠ 0. ∎

**Theorem SS′.** *R1, R2, finite volume, the F⁴ equation, 4 ≤ d ≤ 9, and one point with non-abelian gauge symmetry imply n ≤ 26 − d.*

**Reflections are essential.** For general charges the claim is false (C):
- N = 17: ±e_i with weight 75 and ±e_i±e_j±e_k with weight 1. Similar pairs exist up to N = 399.
- N = 24: the 196560 minimal Leech vectors give exactly c(x²)³. Their reflections do not preserve the lattice, so they cannot be W bosons.

## 4. Lattices with n − k > 16

II_{24+k,k} and U^k⊕D20 satisfy R1, R2 and the hypothesis of SS with Γ = O(L).
- *With any W boson:* excluded by SS′. At the D24 cusp A = −16B < 0; at D20 A = −8B.
- *Without W bosons:* all averages vanish. Nothing in the chain excludes this.

## 5. RR and PP

The repairs of attack90 are used correctly. Missing: SL(2) in d = 4. In PP part 3 the letter n means both a density and the number of multiplets.

## 6. Novelty

- [2508.18401](https://arxiv.org/abs/2508.18401) treats these boundaries and assumes the finite-volume condition of [2412.03640](https://arxiv.org/abs/2412.03640) (abstracts, Q). SS alone is standard geometry of this kind.
- **Closest, not cited:** [2306.07766](https://arxiv.org/abs/2306.07766), d = 8. Anomaly counterterms require a reflective lattice, which gives n ≤ 26. Those above 18 are excluded only if they decompactify (read in part, Q). SS′ supplies that step.
- Lemma 1 has an analogue for reflective modular forms ([2301.12606](https://arxiv.org/abs/2301.12606), search extract, Q).
- 1912.06144 has the bound, by strings. 2110.10157 and 2210.13471 (abstracts) and four short searches show no version of SS′.

## 7. Ratings

| | As written | Repaired |
|---|---|---|
| SS | 3.5 | 4 |
| Consequence | 3 | 5.5 (SS′) |
| NN + OO + PP + QQ + RR + SS | 5.5 | 6 |

The bound is known, and in the limit it is the 1984 anomaly result.

*To raise it:* show that n > 26 − d without W bosons is impossible; derive finite volume; obtain the reduced ranks; prove the F⁴ equation for d = 8, 9. Lemmas 1 to 4 need their own review.
