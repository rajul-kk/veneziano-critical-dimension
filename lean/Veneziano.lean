/-
Machine-checked parts of this project. Build: `lake exe cache get Mathlib.Tactic Mathlib.Analysis.PSeries`, then `lake build`.
-/
import Mathlib.Tactic
import Mathlib.Analysis.PSeries

open Finset Filter Topology

namespace Veneziano

/-! ## Partial waves -/

/-- Gegenbauer polynomial in dimension `D`, normalised to 1 at `x = 1` (Legendre for `D = 3`). -/
noncomputable def P (D x : ℝ) : ℕ → ℝ
  | 0 => 1
  | 1 => x
  | j + 2 => ((2 * (j + 1) + D - 3) * x * P D x (j + 1) - (j + 1) * P D x j) / (j + 1 + D - 3)

/-- For `x ≥ 1` the partial waves are positive and non-decreasing in the spin. -/
theorem P_pos_mono {D x : ℝ} (hD : 3 ≤ D) (hx : 1 ≤ x) (j : ℕ) :
    0 < P D x j ∧ P D x j ≤ P D x (j + 1) := by
  induction j with
  | zero => simp [P, hx]
  | succ j ih =>
    obtain ⟨h0, h1⟩ := ih
    have hpos : 0 < P D x (j + 1) := lt_of_lt_of_le h0 h1
    refine ⟨hpos, ?_⟩
    have hj : (0 : ℝ) ≤ j := Nat.cast_nonneg j
    have hden : (0 : ℝ) < j + 1 + D - 3 := by linarith
    have hs : (0 : ℝ) ≤ 2 * (j + 1) + D - 3 := by linarith
    show P D x (j + 1) ≤ ((2 * (j + 1) + D - 3) * x * P D x (j + 1) - (j + 1) * P D x j) / (j + 1 + D - 3)
    rw [le_div_iff₀ hden]
    have e1 : (2 * (j + 1) + D - 3) * P D x (j + 1) ≤ (2 * (j + 1) + D - 3) * x * P D x (j + 1) := by
      have := mul_le_mul_of_nonneg_left hx (mul_nonneg hs hpos.le)
      nlinarith
    have e2 : ((j : ℝ) + 1) * P D x j ≤ (j + 1) * P D x (j + 1) :=
      mul_le_mul_of_nonneg_left h1 (by linarith)
    nlinarith

/-- Residue of the family at level `n`, `t = (n - 3 m²)(x - 1)/2`, `m2 = m²`. -/
noncomputable def R (m2 r : ℝ) (n : ℕ) (x : ℝ) : ℝ :=
  (∏ i ∈ range n, (1 + (n - 3 * m2) * (x - 1) / 2 + r - m2 + i)) / ∏ i ∈ range n, (1 + r + i)

/-- **The islands are excluded** (RESULTS.md, Theorem 3 part 2): if `m² ≥ r + 1`, every level `n > 3 m²`, `n ≥ 1`,
has a negative partial-wave coefficient in every `D ≥ 3`. -/
theorem islands_excluded {D m2 r : ℝ} {n : ℕ} (hD : 3 ≤ D) (hn : 1 ≤ n) (hk : 3 * m2 < n) (ha : r + 1 ≤ m2)
    (hr : ∀ i : ℕ, 1 + r + i ≠ 0) (c : ℕ → ℝ)
    (hc : ∀ x, R m2 r n x = ∑ j ∈ range (n + 1), c j * P D x j) :
    ∃ j ≤ n, c j < 0 := by
  by_contra hneg
  push Not at hneg
  have hκ : (0 : ℝ) < n - 3 * m2 := by linarith
  have hz : 1 ≤ 1 + 2 * (m2 - r - 1) / (n - 3 * m2) := by
    have : 0 ≤ 2 * (m2 - r - 1) / (n - 3 * m2) := div_nonneg (by linarith) hκ.le
    linarith
  have hzero : R m2 r n (1 + 2 * (m2 - r - 1) / (n - 3 * m2)) = 0 := by
    unfold R
    rw [prod_eq_zero (mem_range.mpr hn), zero_div]
    field_simp
    push_cast
    ring
  rw [hc] at hzero
  have hall := (sum_eq_zero_iff_of_nonneg (fun j hj =>
    mul_nonneg (hneg j (Nat.lt_succ_iff.mp (mem_range.mp hj))) (P_pos_mono hD hz j).1.le)).mp hzero
  have hR : R m2 r n (1 + 2 * (m2 - r) / (n - 3 * m2)) = 0 := by
    rw [hc]
    refine sum_eq_zero fun j hj => ?_
    rcases mul_eq_zero.mp (hall j hj) with h | h
    · rw [h, zero_mul]
    · exact absurd h (P_pos_mono hD hz j).1.ne'
  have hne : R m2 r n (1 + 2 * (m2 - r) / (n - 3 * m2)) ≠ 0 := by
    unfold R
    refine div_ne_zero (prod_ne_zero_iff.mpr fun i _ => ?_) (prod_ne_zero_iff.mpr fun i _ => hr i)
    have : 1 + (n - 3 * m2) * (1 + 2 * (m2 - r) / (n - 3 * m2) - 1) / 2 + r - m2 + i = 1 + (i : ℝ) := by
      field_simp
      ring
    rw [this]
    positivity
  exact hne hR

/-- Level 2, `r = 0`: a non-negative spin-0 coefficient forces `-m²(2+m²)(D-1) ≤ (2-3m²)²`, the bound `D₂`. -/
theorem level_two_bound {D m2 : ℝ} (hD : 3 ≤ D) (c : ℕ → ℝ)
    (hc : ∀ x, R m2 0 2 x = ∑ j ∈ range 3, c j * P D x j) (h0 : 0 ≤ c 0) :
    -m2 * (2 + m2) * (D - 1) ≤ (2 - 3 * m2) ^ 2 := by
  have hD2 : D - 2 ≠ 0 := by linarith
  have p1 : P D 1 2 = 1 := by
    simp only [P]; push_cast; rw [div_eq_one_iff_eq (by intro h; apply hD2; linarith)]; ring
  have p2 : P D (-1) 2 = 1 := by
    simp only [P]; push_cast; rw [div_eq_one_iff_eq (by intro h; apply hD2; linarith)]; ring
  have p3 : (D - 2) * P D 0 2 = -1 := by
    have e : ((0 : ℕ) : ℝ) + 1 + D - 3 = D - 2 := by push_cast; ring
    simp only [P]; rw [e]; field_simp; push_cast; ring
  have h1 := hc 1
  have h2 := hc (-1)
  have h3 := hc 0
  simp only [sum_range_succ, range_zero, sum_empty, p1, p2] at h1 h2 h3
  simp only [P] at h1 h2
  rw [show P D 0 0 = 1 from rfl, show P D 0 1 = 0 from rfl] at h3
  simp only [R, prod_range_succ, range_zero, prod_empty] at h1 h2 h3
  push_cast at h1 h2 h3
  have key : 8 * (D - 1) * c 0 = m2 * (2 + m2) * (D - 1) + (2 - 3 * m2) ^ 2 := by
    linear_combination (-8 * (D - 2)) * h3 - 4 * h1 - 4 * h2 - 8 * c 2 * p3
  nlinarith [mul_nonneg (by linarith : (0 : ℝ) ≤ 8 * (D - 1)) h0]

/-- The bosonic string: at `m² = -1` the level-2 scalar has negative norm for `D > 26`. -/
theorem no_string_above_26 {D : ℝ} (hD : 26 < D) (c : ℕ → ℝ)
    (hc : ∀ x, R (-1) 0 2 x = ∑ j ∈ range 3, c j * P D x j) : c 0 < 0 := by
  by_contra h
  have := level_two_bound (by linarith) c hc (not_lt.mp h)
  linarith

/-! ## Regge behaviour for all `t` forces `r = 0` -/

/-- Residue at level `n` as a function of `Y = m² - t`. -/
noncomputable def a (r Y : ℝ) : ℕ → ℝ
  | 0 => 1
  | n + 1 => a r Y n * (1 - Y + r + n) / (1 + r + n)

theorem partial_sum {r : ℝ} (hr : 0 < r) (Y : ℝ) (N : ℕ) :
    (Y - 1) * ∑ n ∈ range N, a r Y n = r - (r + N) * a r Y N := by
  induction N with
  | zero => simp [a]
  | succ N ih =>
    have : (1 : ℝ) + r + N ≠ 0 := by positivity
    rw [sum_range_succ, mul_add, ih, a]
    push_cast
    field_simp
    ring

/-- `(r + n) a_n → 0` for `Y > 1`. -/
theorem tail_tendsto {r Y : ℝ} (hr : 0 < r) (hY : 1 < Y) :
    Tendsto (fun n : ℕ => (r + n) * a r Y n) atTop (𝓝 0) := by
  obtain ⟨N, hN⟩ := exists_nat_gt Y
  set q : ℝ := (Y - 1) / (r + N + 1) with hq
  have hNr : (0 : ℝ) ≤ N := Nat.cast_nonneg N
  have hq0 : 0 < q := div_pos (by linarith) (by linarith)
  have bound : ∀ n : ℕ, |(r + (n + N : ℕ)) * a r Y (n + N)|
      ≤ |(r + N) * a r Y N| * Real.exp (-(q * ∑ i ∈ range n, 1 / ((i : ℝ) + 1))) := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
      have hb : (0 : ℝ) < r + (n + N : ℕ) := by push_cast; linarith
      have step : (r + (n + 1 + N : ℕ)) * a r Y (n + 1 + N)
          = (r + (n + N : ℕ)) * a r Y (n + N) * (1 - (Y - 1) / (r + (n + N : ℕ))) := by
        have h1 : (1 : ℝ) + r + (n + N : ℕ) ≠ 0 := by linarith
        rw [show n + 1 + N = (n + N) + 1 by ring, a]
        field_simp
        push_cast
        ring
      have f0 : 0 ≤ 1 - (Y - 1) / (r + (n + N : ℕ)) := by
        rw [sub_nonneg, div_le_one hb]; push_cast; linarith
      have f1 : q * (1 / ((n : ℝ) + 1)) ≤ (Y - 1) / (r + (n + N : ℕ)) := by
        rw [hq, div_mul_div_comm, mul_one]
        refine div_le_div_of_nonneg_left (by linarith) hb ?_
        push_cast
        nlinarith [mul_nonneg hn hr.le, mul_nonneg hn hNr]
      have f2 : 1 - (Y - 1) / (r + (n + N : ℕ)) ≤ Real.exp (-(q * (1 / ((n : ℝ) + 1)))) := by
        have := Real.add_one_le_exp (-(q * (1 / ((n : ℝ) + 1))))
        linarith
      rw [step, abs_mul, abs_of_nonneg f0, sum_range_succ, mul_add, neg_add, Real.exp_add, ← mul_assoc]
      exact mul_le_mul ih f2 f0 (by positivity)
  have hH : Tendsto (fun n : ℕ => ∑ i ∈ range n, 1 / ((i : ℝ) + 1)) atTop atTop :=
    Real.tendsto_sum_range_one_div_nat_succ_atTop
  have hE := (Real.tendsto_exp_neg_atTop_nhds_zero.comp (hH.const_mul_atTop hq0)).const_mul |(r + N) * a r Y N|
  rw [mul_zero] at hE
  rw [← tendsto_add_atTop_iff_nat N]
  exact squeeze_zero_norm bound hE

/-- **Sum rule**: the coefficient of `1/s` in the four-point amplitude at `α(t) < -1` is `r/(Y-1)`. -/
theorem sum_rule {r Y : ℝ} (hr : 0 < r) (hY : 1 < Y) :
    Tendsto (fun N => ∑ n ∈ range N, a r Y n) atTop (𝓝 (r / (Y - 1))) := by
  have hY' : Y - 1 ≠ 0 := by linarith
  have h := ((tail_tendsto hr hY).const_sub r).div_const (Y - 1)
  rw [sub_zero] at h
  refine h.congr fun N => ?_
  rw [← partial_sum hr Y N, mul_div_cancel_left₀ _ hY']

/-! ## The six-point ghost -/

/-- Level-2 scalar form of the six-point residue at `r = 0`; `k = 1 + m²`, `e = 2 + m²`. -/
noncomputable def B (D k : ℝ) (u v : Fin 5 → ℝ) : ℝ :=
  k * (1 + k) / 2 * u 0 * v 0 - 2 * k / (1 + k) * u 1 * v 1 + 2 / (1 + k) ^ 2 * u 2 * v 2
    + 2 / (D - 1) * u 3 * v 3 - 1 / (1 + k) * u 4 * v 4

/-- The state φφ. `q` is its |P|² entry, which drops out. -/
noncomputable def v (k q : ℝ) : Fin 5 → ℝ := ![1, (1 + k) / 2, (1 + k) ^ 2 / 4, q, (1 + k) / 2]

/-- The state (level 1, spin 0) φ. -/
noncomputable def u (k s : ℝ) : Fin 5 → ℝ :=
  ![(k + 2) / 2, (1 + k) * (k + 2) / 4, k * (k + 2) ^ 2 / 8,
    s * (k + 2) / 2 + (k - 2) / 2 + k * (k + 2) / (4 * (1 + k)), k * (k + 2) / 4]

/-- The state (level 1, spin 1) φ. -/
noncomputable def w (k s : ℝ) : Fin 5 → ℝ :=
  ![-2, -(1 + k), -(k * (k + 2)) / 2, -2 * s + 2 - k / (1 + k), -k]

/-- **Six-point ghost** (MULTIPARTICLE.md, Theorem 2): for `m² > -1` a combination of the three states has
norm `-(3 + 2m²)/(2(2 + m²)²) < 0`, for every `D` and every value of `q`, `s`. -/
theorem six_point_ghost (D : ℝ) {k : ℝ} (hk : 0 < k) (q s : ℝ) :
    ∃ x y z : ℝ, let f := fun i => x * v k q i + y * u k s i + z * w k s i
      B D k f f = -(1 + 2 * k) / (2 * (1 + k) ^ 2) ∧ B D k f f < 0 := by
  have h1 : (1 : ℝ) + k ≠ 0 := by positivity
  set h := -2 * s + 2 - k / (1 + k) + 2 * q with hh
  have e : ∀ i, 2 * v k q i + (-(h / k)) * u k s i + (1 - h / k * ((k + 2) / 4)) * w k s i
      = (![0, 0, 1 / 2, 0, 1] : Fin 5 → ℝ) i := by
    intro i
    fin_cases i <;> simp [v, u, w, hh] <;> field_simp <;> ring
  refine ⟨2, -(h / k), 1 - h / k * ((k + 2) / 4), ?_⟩
  have val : B D k (![0, 0, 1 / 2, 0, 1]) (![0, 0, 1 / 2, 0, 1]) = -(1 + 2 * k) / (2 * (1 + k) ^ 2) := by
    simp [B]
    field_simp
    ring
  intro f
  have hf : f = ![0, 0, 1 / 2, 0, 1] := funext e
  rw [hf, val]
  refine ⟨rfl, div_neg_of_neg_of_pos (by linarith) (by positivity)⟩

/-- The determinant of the Gram matrix of the three states. -/
theorem gram_det {D k : ℝ} (hD : D ≠ 1) (hk : 0 < k) (q s : ℝ) :
    Matrix.det !![B D k (v k q) (v k q), B D k (v k q) (u k s), B D k (v k q) (w k s);
                  B D k (u k s) (v k q), B D k (u k s) (u k s), B D k (u k s) (w k s);
                  B D k (w k s) (v k q), B D k (w k s) (u k s), B D k (w k s) (w k s)]
      = -k ^ 4 / (4 * (D - 1) * (1 + k)) := by
  have h1 : (1 : ℝ) + k ≠ 0 := by positivity
  have h2 : D - 1 ≠ 0 := sub_ne_zero.mpr hD
  rw [Matrix.det_fin_three]
  simp [B, v, u, w]
  field_simp
  ring

/-! ## The inequality behind Regge behaviour for every number of particles -/

/-- `Σ (1 - U_i) ≥ 1 - ∏ U_i` on `[0, 1]`. -/
theorem sum_one_sub {ι : Type*} (S : Finset ι) (U : ι → ℝ) (h0 : ∀ i ∈ S, 0 ≤ U i) (h1 : ∀ i ∈ S, U i ≤ 1) :
    1 - ∏ i ∈ S, U i ≤ ∑ i ∈ S, (1 - U i) := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | insert i S hi ih =>
    rw [prod_insert hi, sum_insert hi]
    have a0 := h0 i (mem_insert_self i S)
    have a1 := h1 i (mem_insert_self i S)
    have p1 : ∏ j ∈ S, U j ≤ 1 :=
      prod_le_one₀ (fun j hj => h0 j (mem_insert_of_mem hj)) (fun j hj => h1 j (mem_insert_of_mem hj))
    have := ih (fun j hj => h0 j (mem_insert_of_mem hj)) (fun j hj => h1 j (mem_insert_of_mem hj))
    nlinarith [mul_nonneg (sub_nonneg.mpr a1) (sub_nonneg.mpr p1)]

end Veneziano
