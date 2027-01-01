/-
Core steps of Theorem 48 and Propositions 47 and 49 to 52 (MULTIPARTICLE.md): sums, colour signs, mixing. Build: see Veneziano.lean.
-/
import Mathlib.Tactic
import Mathlib.Analysis.PSeries

open Filter Topology Finset

namespace Forced

/-- Step 2: positivity in the two exotic colour channels bounds the single trace by the double traces. -/
theorem colour_bound {S c : ℝ} (hS : 0 ≤ S + 2 * c) (hA : 0 ≤ S - 2 * c) : 2 * |c| ≤ S := by
  rcases abs_cases c with ⟨h, _⟩ | ⟨h, _⟩ <;> rw [h] <;> linarith

/-- Step 5: if `(μ - t) ∑ a m t` stays bounded, each level is bounded and the weights fall to zero, the weighted sum has no pole at `μ`. -/
theorem no_pole (a : ℕ → ℝ → ℝ) (w : ℕ → ℝ) (μ C : ℝ) (b : ℕ → ℝ)
    (ha : ∀ m t, 0 ≤ t → t < μ → 0 ≤ a m t) (hb : ∀ m t, 0 ≤ t → t < μ → a m t ≤ b m)
    (hs : ∀ t, 0 ≤ t → t < μ → Summable fun m => a m t)
    (hC : ∀ t, 0 ≤ t → t < μ → (μ - t) * ∑' m, a m t ≤ C)
    (hw : Tendsto w atTop (𝓝 0)) :
    ∀ ε > 0, ∃ δ > 0, ∀ t, 0 ≤ t → t < μ → μ - t < δ → |(μ - t) * ∑' m, w m * a m t| ≤ ε := by
  intro ε hε
  have hC' : 0 < |C| + 1 := by positivity
  obtain ⟨M, hM⟩ := (Metric.tendsto_atTop.mp hw) (ε / (2 * (|C| + 1))) (by positivity)
  set B := ∑ m ∈ range M, |w m| * |b m| with hB
  have hB0 : 0 ≤ B := sum_nonneg fun _ _ => by positivity
  refine ⟨ε / (2 * (B + 1)), by positivity, fun t h0 h1 hδ => ?_⟩
  have hpos : 0 < μ - t := by linarith
  set η := ε / (2 * (|C| + 1)) with hη
  have hη0 : 0 < η := by positivity
  have hle : ∀ m, |w m * a m t| ≤ (if m < M then |w m| * |b m| else 0) + η * a m t := by
    intro m
    have h2 := ha m t h0 h1
    rw [abs_mul, abs_of_nonneg h2]
    split_ifs with h
    · have := mul_le_mul_of_nonneg_left ((hb m t h0 h1).trans (le_abs_self _)) (abs_nonneg (w m))
      nlinarith [mul_nonneg hη0.le h2]
    · have h3 := hM m (not_lt.mp h)
      rw [Real.dist_eq, sub_zero] at h3
      nlinarith
  have hfin : HasSum (fun m => if m < M then |w m| * |b m| else 0) B := by
    have : HasSum (fun m => if m < M then |w m| * |b m| else 0) (∑ m ∈ range M, if m < M then |w m| * |b m| else 0) :=
      hasSum_sum_of_ne_finset_zero fun m hm => if_neg (by simpa using hm)
    rwa [sum_congr rfl (fun m hm => if_pos (mem_range.mp hm))] at this
  have hsum := hfin.add ((hs t h0 h1).hasSum.mul_left η)
  have hab : Summable fun m => |w m * a m t| := Summable.of_nonneg_of_le (fun _ => abs_nonneg _) hle hsum.summable
  have key : |∑' m, w m * a m t| ≤ B + η * ∑' m, a m t := by
    calc |∑' m, w m * a m t| ≤ ∑' m, |w m * a m t| := by
          simpa [Real.norm_eq_abs] using norm_tsum_le_tsum_norm (f := fun m => w m * a m t) hab
      _ ≤ _ := hab.tsum_le_tsum hle hsum.summable |>.trans_eq hsum.tsum_eq
  rw [abs_mul, abs_of_pos hpos]
  have e1 : (μ - t) * B ≤ ε / 2 := by
    have : (μ - t) * (B + 1) ≤ ε / 2 := by
      have := mul_le_mul_of_nonneg_right hδ.le (by positivity : 0 ≤ B + 1)
      calc _ ≤ _ := this
        _ = ε / 2 := by field_simp
    nlinarith
  have e2 : η * ((μ - t) * ∑' m, a m t) ≤ ε / 2 := by
    have h4 : (μ - t) * ∑' m, a m t ≤ |C| + 1 := (hC t h0 h1).trans (by linarith [le_abs_self C])
    calc _ ≤ η * (|C| + 1) := mul_le_mul_of_nonneg_left h4 hη0.le
      _ = ε / 2 := by rw [hη]; field_simp
  calc (μ - t) * |∑' m, w m * a m t| ≤ (μ - t) * (B + η * ∑' m, a m t) := mul_le_mul_of_nonneg_left key hpos.le
    _ = (μ - t) * B + η * ((μ - t) * ∑' m, a m t) := by ring
    _ ≤ ε := by linarith

/-- Proposition 49: a positive symmetric form with zero diagonal entries has no off-diagonal entry. -/
theorem zero_diagonal {k : ℝ} (h : ∀ x y : ℝ, 0 ≤ x * 0 * x + 2 * x * y * k + y * 0 * y) : k = 0 := by
  have h1 := h 1 1
  have h2 := h 1 (-1)
  linarith

/-- Proposition 50: a mixture of amplitudes with fixed coupling and lightest level has arbitrarily weak gravity. -/
theorem mixing_weak (ε : ℝ) (hε : 0 < ε) :
    ∃ w M : ℝ, 0 < w ∧ w < 1 ∧ 1 < M ∧ w * 1 + (1 - w) * (1 / M) < ε := by
  refine ⟨min (ε / 4) (1 / 2), 1 + 4 / ε, by positivity, ?_, by simp; positivity, ?_⟩
  · exact (min_le_right _ _).trans_lt (by norm_num)
  · have h1 : min (ε / 4) (1 / 2) ≤ ε / 4 := min_le_left _ _
    have h0 : 0 < min (ε / 4) (1 / 2) := by positivity
    have h2 : 1 / (1 + 4 / ε) ≤ ε / 4 := by
      rw [div_le_div_iff₀ (by positivity) (by norm_num)]
      field_simp
      linarith
    have h3 : 0 < 1 / (1 + 4 / ε) := by positivity
    nlinarith

/-- Proposition 51: factorisation of the six-point massless pole forces all members of a mixture to agree. -/
theorem mixing_dies {ι : Type*} (I : Finset ι) (w a : ι → ℝ) (hw : ∀ i ∈ I, 0 < w i) (h1 : ∑ i ∈ I, w i = 1)
    (h : ∑ i ∈ I, w i * (a i * a i) = (∑ i ∈ I, w i * a i) * ∑ i ∈ I, w i * a i) :
    ∀ i ∈ I, a i = ∑ j ∈ I, w j * a j := by
  set m := ∑ j ∈ I, w j * a j with hm
  have h0 : ∑ i ∈ I, w i * (a i - m) ^ 2 = 0 := by
    have : ∀ i, w i * (a i - m) ^ 2 = w i * (a i * a i) - 2 * m * (w i * a i) + m ^ 2 * w i := fun i => by ring
    simp_rw [this]
    rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, h, h1, ← hm]
    ring
  intro i hi
  have := (sum_eq_zero_iff_of_nonneg fun j hj => mul_nonneg (hw j hj).le (sq_nonneg _)).mp h0 i hi
  rcases mul_eq_zero.mp this with h2 | h2
  · exact absurd h2 (hw i hi).ne'
  · linarith [pow_eq_zero_iff (two_ne_zero) |>.mp h2]

/-- If the norms `k (k-1) ... (k-n+1)` of n equal gluons are all non-negative, `k` is a natural number. -/
theorem level_integer (k : ℝ) (h : ∀ n : ℕ, 0 ≤ ∏ i ∈ range n, (k - i)) : ∃ n : ℕ, k = n := by
  by_contra hc
  push Not at hc
  have hk : 0 ≤ k := by simpa using h 1
  have hlt : (⌊k⌋₊ : ℝ) < k := lt_of_le_of_ne (Nat.floor_le hk) (Ne.symm (hc _))
  have hgt : k < ⌊k⌋₊ + 1 := Nat.lt_floor_add_one k
  have hn := h (⌊k⌋₊ + 2)
  rw [prod_range_succ] at hn
  have hp : 0 < ∏ i ∈ range (⌊k⌋₊ + 1), (k - i) := prod_pos fun i hi => by
    have : (i : ℝ) ≤ ⌊k⌋₊ := by exact_mod_cast Nat.lt_succ_iff.mp (mem_range.mp hi)
    linarith
  push_cast at hn
  nlinarith

/-- Proposition 47, last step: a finite non-empty set of classes invariant under its own translations is a subgroup. -/
theorem classes_subgroup {G : Type*} [AddCommGroup G] [DecidableEq G] (A : Finset G) (hne : A.Nonempty)
    (h : ∀ a ∈ A, A.image (· + a) = A) : ∃ H : AddSubgroup G, (H : Set G) = A := by
  have add : ∀ a ∈ A, ∀ b ∈ A, b + a ∈ A := fun a ha b hb => by
    rw [← h a ha]; exact mem_image_of_mem _ hb
  have zero : (0 : G) ∈ A := by
    obtain ⟨a, ha⟩ := hne
    have : a ∈ A.image (· + a) := by rw [h a ha]; exact ha
    obtain ⟨b, hb, e⟩ := mem_image.mp this
    have : b = 0 := by simpa using e
    exact this ▸ hb
  refine ⟨{ carrier := A, add_mem' := fun {a b} ha hb => add b hb a ha, zero_mem' := zero, neg_mem' := fun {a} ha => ?_ }, rfl⟩
  have : (0 : G) ∈ A.image (· + a) := by rw [h a ha]; exact zero
  obtain ⟨b, hb, e⟩ := mem_image.mp this
  have : b = -a := eq_neg_of_add_eq_zero_left e
  exact this ▸ hb

/-- Proposition 52(b): weights of strings in gggg (w), gggh (v), gghh (u), hhhh (x) that obey unitarity and the pole conditions select one string scale. -/
theorem one_string {ι : Type*} (I : Finset ι) (w v u x q : ι → ℝ) (r : ℝ) (hr : 0 < r)
    (hw : ∀ i ∈ I, 0 ≤ w i) (hx : ∀ i ∈ I, 0 ≤ x i) (hq : ∀ i ∈ I, 0 < q i)
    (hux : ∀ i ∈ I, u i ^ 2 ≤ w i * x i) (hvu : ∀ i ∈ I, v i ^ 2 ≤ w i * u i)
    (sw : ∑ i ∈ I, w i = 1) (sK : ∑ i ∈ I, w i * q i ^ 2 = r ^ 2) (su : ∑ i ∈ I, u i * q i ^ 2 = r ^ 2)
    (sx : ∑ i ∈ I, x i * q i ^ 2 = r ^ 2) (sv : ∑ i ∈ I, v i * q i = r) :
    ∀ i ∈ I, w i = 0 ∨ q i = r := by
  have h2u : ∀ i ∈ I, 0 ≤ w i + x i - 2 * u i := fun i hi => by
    by_contra h
    have h1 : 0 < 2 * u i - (w i + x i) := by linarith
    have h2 : 0 < 2 * u i + (w i + x i) := by linarith [hw i hi, hx i hi]
    nlinarith [mul_pos h1 h2, hux i hi, sq_nonneg (w i - x i)]
  have s0 : ∑ i ∈ I, (w i + x i - 2 * u i) * q i ^ 2 = 0 := by
    have : ∀ i, (w i + x i - 2 * u i) * q i ^ 2 = w i * q i ^ 2 + x i * q i ^ 2 - 2 * (u i * q i ^ 2) := fun i => by ring
    simp_rw [this]
    rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, sK, sx, su]
    ring
  have hu : ∀ i ∈ I, u i = w i := fun i hi => by
    have h := (sum_eq_zero_iff_of_nonneg fun j hj => mul_nonneg (h2u j hj) (sq_nonneg (q j))).mp s0 i hi
    have h3 : w i + x i - 2 * u i = 0 := (mul_eq_zero.mp h).resolve_right (pow_ne_zero 2 (hq i hi).ne')
    have h4 := hux i hi
    rw [show x i = 2 * u i - w i by linarith] at h4
    have h5 : (u i - w i) ^ 2 = 0 := le_antisymm (by nlinarith) (sq_nonneg _)
    linarith [pow_eq_zero_iff two_ne_zero |>.mp h5]
  have hv : ∀ i ∈ I, v i ≤ w i := fun i hi => by
    have := hvu i hi
    rw [hu i hi] at this
    by_contra h
    nlinarith [mul_pos (show 0 < v i - w i by linarith) (show 0 < v i + w i by linarith [hw i hi])]
  have hvq : r ≤ ∑ i ∈ I, w i * q i := by
    rw [← sv]; exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hv i hi) (hq i hi).le
  have hnn : ∀ i ∈ I, 0 ≤ w i * (q i - r) ^ 2 := fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have h0 : ∑ i ∈ I, w i * (q i - r) ^ 2 = 0 := by
    refine le_antisymm ?_ (sum_nonneg hnn)
    have : ∀ i, w i * (q i - r) ^ 2 = w i * q i ^ 2 - 2 * r * (w i * q i) + r ^ 2 * w i := fun i => by ring
    simp_rw [this]
    rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, sK, sw]
    nlinarith
  intro i hi
  rcases mul_eq_zero.mp ((sum_eq_zero_iff_of_nonneg hnn).mp h0 i hi) with h | h
  · exact Or.inl h
  · exact Or.inr (by linarith [pow_eq_zero_iff two_ne_zero |>.mp h])

end Forced
