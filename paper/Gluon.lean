/-
The counting rule, the zeros of det F, and rigidity. Lean 4 with Mathlib v4.37.1; check with `lake env lean Gluon.lean`.
-/
import Mathlib.Tactic
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Complex.CauchyIntegral
import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Analysis.SpecialFunctions.Gamma.Beta
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.LinearAlgebra.Matrix.Permutation

open Finset Metric

namespace Gluon

/-- `sin (κ x) / κ`, and `x` for `κ = 0`. -/
noncomputable def S (κ x : ℂ) : ℂ := if κ = 0 then x else Complex.sin (κ * x) / κ

/-- `cos (κ x)`. -/
noncomputable def C (κ x : ℂ) : ℂ := Complex.cos (κ * x)

theorem S_zero (κ : ℂ) : S κ 0 = 0 := by simp [S]

theorem C_zero (κ : ℂ) : C κ 0 = 1 := by simp [C]

theorem S_deriv (κ x : ℂ) : HasDerivAt (S κ) (C κ x) x := by
  by_cases h : κ = 0
  · have : S κ = id := by funext y; simp [S, h]
    rw [this]; simpa [C, h] using hasDerivAt_id x
  · have : S κ = fun y => Complex.sin (κ * y) / κ := by funext y; simp [S, h]
    rw [this]
    have h1 := (((hasDerivAt_id x).const_mul κ).csin).div_const κ
    exact h1.congr_deriv (by simp [C, h])

theorem C_deriv (κ x : ℂ) : HasDerivAt (C κ) (-(κ ^ 2 * S κ x)) x := by
  have h1 := ((hasDerivAt_id x).const_mul κ).ccos
  refine h1.congr_deriv ?_
  by_cases h : κ = 0
  · simp [h]
  · simp only [S, h, ite_false, id, mul_one]; field_simp

theorem C_sq_add (κ x : ℂ) : C κ x ^ 2 + κ ^ 2 * S κ x ^ 2 = 1 := by
  by_cases h : κ = 0
  · simp [C, h]
  · simp only [C, S, h, ite_false]
    field_simp
    linear_combination Complex.sin_sq_add_cos_sq (κ * x)

theorem S_add (κ x y : ℂ) : S κ (x + y) = S κ x * C κ y + C κ x * S κ y := by
  by_cases h : κ = 0
  · simp [C, S, h]
  · simp only [C, S, h, ite_false, mul_add, Complex.sin_add]; field_simp

theorem C_add (κ x y : ℂ) : C κ (x + y) = C κ x * C κ y - κ ^ 2 * (S κ x * S κ y) := by
  by_cases h : κ = 0
  · simp [C, h]
  · simp only [C, S, h, ite_false, mul_add, Complex.cos_add]; field_simp

/-- Theorem 3.1, step 5: the product around five slots makes `u` a function of `b` times a function of `c`. -/
theorem u_factorises (u : ℂ → ℂ → ℂ) (b b₀ c c₀ m e : ℂ)
    (h : ∀ b' ∈ ({b, b₀} : Set ℂ), ∀ c' ∈ ({c, c₀} : Set ℂ),
      u (-(b' + m + e)) b' * u b' c' * u c' (m - c') * u (m - c') e * u e (-(b' + m + e)) = 1) :
    u b c * u b₀ c₀ = u b c₀ * u b₀ c := by
  have h1 := h b (by simp) c (by simp)
  have h2 := h b (by simp) c₀ (by simp)
  have h3 := h b₀ (by simp) c (by simp)
  have h4 := h b₀ (by simp) c₀ (by simp)
  have n : u (-(b + m + e)) b * u e (-(b + m + e)) * (u c (m - c) * u (m - c) e) *
      (u (-(b₀ + m + e)) b₀ * u e (-(b₀ + m + e)) * (u c₀ (m - c₀) * u (m - c₀) e)) ≠ 0 := by
    intro h0
    refine one_ne_zero (α := ℂ) ?_
    linear_combination (u b c * u b₀ c₀) * h0 - h4 -
      (u (-(b₀ + m + e)) b₀ * u b₀ c₀ * u c₀ (m - c₀) * u (m - c₀) e * u e (-(b₀ + m + e))) * h1
  refine mul_left_cancel₀ n ?_
  linear_combination h1 * (u (-(b₀ + m + e)) b₀ * u b₀ c₀ * u c₀ (m - c₀) * u (m - c₀) e * u e (-(b₀ + m + e))) + h4 -
    h2 * (u (-(b₀ + m + e)) b₀ * u b₀ c * u c (m - c) * u (m - c) e * u e (-(b₀ + m + e))) - h3

/-- Theorem 3.1, step 6: the determinants of four slots obey the functional equation. -/
theorem functional_equation (φ : ℂ → ℂ) (x y z : ℂ) (r : Fin 4 → ℂ × ℂ)
    (d : ℂ × ℂ → ℂ × ℂ → ℂ) (hd : ∀ v w, d v w = v.1 * w.2 - v.2 * w.1)
    (h12 : d (r 0) (r 1) = φ x) (h23 : d (r 1) (r 2) = φ y) (h34 : d (r 2) (r 3) = φ z)
    (h13 : d (r 0) (r 2) = φ (x + y)) (h24 : d (r 1) (r 3) = φ (y + z)) (h14 : d (r 0) (r 3) = φ (x + y + z)) :
    φ (x + y) * φ (y + z) = φ x * φ z + φ y * φ (x + y + z) := by
  rw [← h12, ← h23, ← h34, ← h13, ← h24, ← h14]
  simp only [hd]; ring

/-- Theorem 3.1, step 6: the only solutions of the functional equation that are regular at 0 and vanish there are multiples of `sin (κ x) / κ` and `x`. -/
theorem sine_of_functional {φ : ℂ → ℂ} {r : ℝ} (hr : 0 < r) (hφ : DifferentiableOn ℂ φ (ball 0 r)) (h0 : φ 0 = 0)
    (hf : ∀ x ∈ ball (0 : ℂ) (r / 3), ∀ y ∈ ball (0 : ℂ) (r / 3), ∀ z ∈ ball (0 : ℂ) (r / 3),
      φ (x + y) * φ (y + z) = φ x * φ z + φ y * φ (x + y + z)) :
    ∃ c κ : ℂ, ∀ x ∈ ball (0 : ℂ) (r / 3), φ x = c * S κ x := by
  have hr3 : 0 < r / 3 := by positivity
  have h03 : (0 : ℂ) ∈ ball (0 : ℂ) (r / 3) := mem_ball_self hr3
  have big : ∀ x ∈ ball (0 : ℂ) (r / 3), x ∈ ball (0 : ℂ) r := fun x hx => ball_subset_ball (by linarith) hx
  have add : ∀ x ∈ ball (0 : ℂ) (r / 3), ∀ z ∈ ball (0 : ℂ) (r / 3), x + z ∈ ball (0 : ℂ) r := by
    intro x hx z hz
    rw [mem_ball_zero_iff] at *
    linarith [norm_add_le x z]
  have d1 : ∀ x ∈ ball (0 : ℂ) r, HasDerivAt φ (deriv φ x) x := fun x hx =>
    (hφ.differentiableAt (isOpen_ball.mem_nhds hx)).hasDerivAt
  have d2 : ∀ x ∈ ball (0 : ℂ) r, HasDerivAt (deriv φ) (deriv (deriv φ) x) x := fun x hx =>
    ((hφ.deriv isOpen_ball).differentiableAt (isOpen_ball.mem_nhds hx)).hasDerivAt
  have d3 : HasDerivAt (deriv (deriv φ)) (deriv (deriv (deriv φ)) 0) 0 :=
    (((hφ.deriv isOpen_ball).deriv isOpen_ball).differentiableAt (isOpen_ball.mem_nhds (big 0 h03))).hasDerivAt
  set c := deriv φ 0 with hc
  -- derivative in y at y = 0
  have A : ∀ x ∈ ball (0 : ℂ) (r / 3), ∀ z ∈ ball (0 : ℂ) (r / 3),
      deriv φ x * φ z + φ x * deriv φ z = c * φ (x + z) := by
    intro x hx z hz
    have hxz := add x hx z hz
    have l1 : HasDerivAt (fun y => φ (x + y)) (deriv φ x) 0 := by
      have := d1 x (big x hx); rw [← add_zero x] at this; simpa using this.comp_const_add x 0
    have l2 : HasDerivAt (fun y => φ (y + z)) (deriv φ z) 0 := by
      have := d1 z (big z hz); rw [← zero_add z] at this; simpa using this.comp_add_const 0 z
    have l3 : HasDerivAt (fun y => φ (x + y + z)) (deriv φ (x + z)) 0 := by
      have h := d1 (x + z) hxz
      have e : x + z = (x + z) + 0 := (add_zero _).symm
      rw [e] at h
      have := h.comp_const_add (x + z) 0
      simp only [add_zero] at this
      convert this using 2
      ring
    have L := l1.mul l2
    have R := ((hasDerivAt_const (0 : ℂ) (φ x * φ z)).add ((d1 0 (big 0 h03)).mul l3))
    have E : (fun y => φ (x + y)) * (fun y => φ (y + z)) =ᶠ[nhds 0] (fun _ => φ x * φ z) + φ * fun y => φ (x + y + z) := by
      filter_upwards [isOpen_ball.mem_nhds h03] with y hy
      simpa using hf x hx y hy z hz
    have := L.unique (R.congr_of_eventuallyEq E)
    simpa [h0] using this
  -- the two derivatives of A agree
  have B : ∀ x ∈ ball (0 : ℂ) (r / 3), ∀ z ∈ ball (0 : ℂ) (r / 3),
      deriv (deriv φ) x * φ z = φ x * deriv (deriv φ) z := by
    intro x hx z hz
    have hxz := add x hx z hz
    have Rx : HasDerivAt (fun t => c * φ (t + z)) (c * deriv φ (x + z)) x := ((d1 _ hxz).comp_add_const x z).const_mul c
    have Rz : HasDerivAt (fun t => c * φ (x + t)) (c * deriv φ (x + z)) z := ((d1 _ hxz).comp_const_add x z).const_mul c
    have Lx := ((d2 x (big x hx)).mul_const (φ z)).add ((d1 x (big x hx)).mul_const (deriv φ z))
    have Lz := ((d1 z (big z hz)).const_mul (deriv φ x)).add ((d2 z (big z hz)).const_mul (φ x))
    have e1 := Lx.unique (Rx.congr_of_eventuallyEq (by
      filter_upwards [isOpen_ball.mem_nhds hx] with t ht using A t ht z hz))
    have e2 := Lz.unique (Rz.congr_of_eventuallyEq (by
      filter_upwards [isOpen_ball.mem_nhds hz] with t ht using A x hx t ht))
    linear_combination e1 - e2
  -- a function with zero derivative on the ball is constant
  have const : ∀ g : ℂ → ℂ, (∀ x ∈ ball (0 : ℂ) (r / 3), HasDerivAt g 0 x) → ∀ x ∈ ball (0 : ℂ) (r / 3), g x = g 0 := by
    intro g hg x hx
    exact (convex_ball (0 : ℂ) (r / 3)).is_const_of_fderivWithin_eq_zero (𝕜 := ℂ)
      (fun y hy => (hg y hy).differentiableAt.differentiableWithinAt)
      (fun y hy => by
        rw [fderivWithin_of_isOpen isOpen_ball hy, (hg y hy).hasFDerivAt.fderiv]
        ext; simp) hx h03
  by_cases hc0 : c = 0
  · refine ⟨0, 0, fun x hx => ?_⟩
    have := const (fun t => φ t * φ t) (fun t ht => by
      have h := (d1 t (big t ht)).mul (d1 t (big t ht))
      have a := A t ht t ht
      rw [hc0, zero_mul] at a
      rw [a] at h
      exact h) x hx
    simp only [h0, mul_zero] at this
    simpa using this
  obtain ⟨κ, hκ⟩ := IsAlgClosed.exists_pow_nat_eq (-(deriv (deriv (deriv φ)) 0 / c)) (n := 2) (by norm_num)
  have ode : ∀ x ∈ ball (0 : ℂ) (r / 3), deriv (deriv φ) x = -(κ ^ 2 * φ x) := by
    intro x hx
    have Lz := (d1 0 (big 0 h03)).const_mul (deriv (deriv φ) x)
    have Rz := d3.const_mul (φ x)
    have := Lz.unique (Rz.congr_of_eventuallyEq (by
      filter_upwards [isOpen_ball.mem_nhds h03] with t ht using B x hx t ht))
    rw [hκ]
    rw [← hc] at this
    field_simp
    linear_combination this
  refine ⟨c, κ, fun x hx => ?_⟩
  have e1 := const (fun t => φ t * C κ t - deriv φ t * S κ t) (fun t ht => by
    have h := ((d1 t (big t ht)).mul (C_deriv κ t)).sub ((d2 t (big t ht)).mul (S_deriv κ t))
    rw [ode t ht] at h
    convert h using 1; ring) x hx
  have e2 := const (fun t => κ ^ 2 * (φ t * S κ t) + deriv φ t * C κ t) (fun t ht => by
    have h := (((d1 t (big t ht)).mul (S_deriv κ t)).const_mul (κ ^ 2)).add ((d2 t (big t ht)).mul (C_deriv κ t))
    rw [ode t ht] at h
    convert h using 1; ring) x hx
  simp only [h0, S_zero, C_zero, mul_zero, zero_mul, sub_zero, mul_one, zero_add] at e1 e2
  linear_combination C κ x * e1 + S κ x * e2 - φ x * C_sq_add κ x

/-- Theorem 3.1, step 7: every solution of the recursion for the slots is a fixed combination of `cos (κ Σ)` and `sin (κ Σ) / κ`, and the combination is invertible if the first two slots are independent. -/
theorem recursion_solved {V : Type*} [AddCommGroup V] [Module ℂ V] (κ : ℂ) (N : ℕ) (σ : ℕ → ℂ) (r : ℕ → V)
    (hσ : ∀ k < N, S κ (σ k) ≠ 0)
    (h : ∀ k, k + 1 < N → S κ (σ k) • r (k + 2) = -S κ (σ (k + 1)) • r k + S κ (σ k + σ (k + 1)) • r (k + 1)) (hN : 0 < N) :
    ∃ a b : V, (∀ k ≤ N, r k = C κ (∑ j ∈ range k, σ j) • a + S κ (∑ j ∈ range k, σ j) • b) ∧
      (LinearIndependent ℂ ![r 0, r 1] → LinearIndependent ℂ ![a, b]) := by
  have s0 := hσ 0 hN
  set b := (S κ (σ 0))⁻¹ • (r 1 - C κ (σ 0) • r 0) with hb
  have h1 : r 1 = C κ (σ 0) • r 0 + S κ (σ 0) • b := by
    rw [hb, smul_smul, mul_inv_cancel₀ s0, one_smul]; abel
  clear_value b
  refine ⟨r 0, b, ?_, ?_⟩
  · have key : ∀ k, (k ≤ N → r k = C κ (∑ j ∈ range k, σ j) • r 0 + S κ (∑ j ∈ range k, σ j) • b) ∧
        (k + 1 ≤ N → r (k + 1) = C κ (∑ j ∈ range (k + 1), σ j) • r 0 + S κ (∑ j ∈ range (k + 1), σ j) • b) := by
      intro k
      induction k with
      | zero => exact ⟨fun _ => by simp [S_zero, C_zero], fun _ => by simpa using h1⟩
      | succ k ih =>
        refine ⟨ih.2, fun hk => ?_⟩
        have hk' : k + 1 < N := by omega
        have e := h k hk'
        rw [ih.1 (by omega), ih.2 (by omega)] at e
        refine smul_right_injective V (hσ k (by omega)) ?_
        simp only
        rw [e]
        simp only [sum_range_succ]
        generalize ∑ j ∈ range k, σ j = s
        have q := C_sq_add κ (σ k)
        simp only [S_add, C_add]
        match_scalars
        · linear_combination (C κ s * S κ (σ (k + 1))) * q
        · linear_combination (S κ s * S κ (σ (k + 1))) * q
    exact fun k => (key k).1
  · intro hi
    rw [LinearIndependent.pair_iff] at hi ⊢
    intro s t hst
    have := hi (S κ (σ 0) * s - t * C κ (σ 0)) t (by
      rw [h1]
      calc _ = S κ (σ 0) • (s • r 0 + t • b) := by module
        _ = 0 := by rw [hst, smul_zero])
    obtain ⟨p, q⟩ := this
    subst q
    simpa [s0] using p

/-- Lemma 4.1, last step: `m + 1` functions in a space of dimension `d` with one relation leave at most `m d` dimensions. -/
theorem soft_count {V : Type*} [AddCommGroup V] [Module ℂ V] [FiniteDimensional ℂ V] {m : ℕ} (t : Fin (m + 1) → ℂ)
    (x₀ : Fin (m + 1)) (ht : t x₀ ≠ 0) (W : Submodule ℂ (Fin (m + 1) → V)) (hW : ∀ D ∈ W, ∑ x, t x • D x = 0) :
    Module.finrank ℂ W ≤ m * Module.finrank ℂ V := by
  let f : (Fin (m + 1) → V) →ₗ[ℂ] V := ∑ x, t x • LinearMap.proj x
  have hf : ∀ D, f D = ∑ x, t x • D x := fun D => by simp [f, LinearMap.sum_apply]
  have hs : Function.Surjective f := fun v => ⟨Pi.single x₀ ((t x₀)⁻¹ • v), by
    rw [hf, sum_eq_single x₀]
    · rw [Pi.single_eq_same, smul_smul, mul_inv_cancel₀ ht, one_smul]
    · intro x _ hx; rw [Pi.single_eq_of_ne hx, smul_zero]
    · simp⟩
  have h1 := LinearMap.finrank_range_add_finrank_ker f
  rw [LinearMap.range_eq_top.mpr hs, finrank_top, Module.finrank_pi_fintype, sum_const, card_univ, Fintype.card_fin, smul_eq_mul] at h1
  have h2 : Module.finrank ℂ W ≤ Module.finrank ℂ (LinearMap.ker f) :=
    Submodule.finrank_mono fun D hD => by rw [LinearMap.mem_ker, hf]; exact hW D hD
  have h3 : (m + 1) * Module.finrank ℂ V = m * Module.finrank ℂ V + Module.finrank ℂ V := by ring
  omega

/-- Corollary 4.3: where the determinant formula gives a finite non-zero value. `num` and `den` are the channels in the numerator and denominator. -/
theorem det_regular {ι : Type*} [DecidableEq ι] (num den : Finset ι) (m : ι → ℕ) (s : ι → ℂ) (I : ι)
    (other : ∀ J, J ≠ I → ∀ k : ℤ, s J ≠ k)
    (hI : (∀ k : ℤ, k ≠ 0 → s I ≠ k) ∨ ((∃ k : ℕ, s I = k) ∧ I ∉ den) ∨ ((∃ k : ℕ, s I = -k) ∧ I ∉ num)) :
    (∀ J ∈ num, ∀ n : ℕ, 1 + s J ≠ -n) ∧ (∀ J ∈ den, ∀ n : ℕ, 1 - s J ≠ -n) ∧
      (∏ J ∈ num, Complex.Gamma (1 + s J) ^ m J) / ∏ J ∈ den, Complex.Gamma (1 - s J) ^ m J ≠ 0 := by
  have hn : ∀ J ∈ num, ∀ n : ℕ, 1 + s J ≠ -n := by
    intro J hJ n h
    have e : s J = ((-(n : ℤ) - 1 : ℤ) : ℂ) := by push_cast; linear_combination h
    by_cases hJI : J = I
    · subst hJI
      rcases hI with h1 | ⟨⟨k, hk⟩, _⟩ | ⟨_, h1⟩
      · exact h1 _ (by omega) e
      · rw [hk] at e
        have : (k : ℤ) = -(n : ℤ) - 1 := by exact_mod_cast e
        omega
      · exact h1 hJ
    · exact other J hJI _ e
  have hd : ∀ J ∈ den, ∀ n : ℕ, 1 - s J ≠ -n := by
    intro J hJ n h
    have e : s J = (((n : ℤ) + 1 : ℤ) : ℂ) := by push_cast; linear_combination -h
    by_cases hJI : J = I
    · subst hJI
      rcases hI with h1 | ⟨_, h1⟩ | ⟨⟨k, hk⟩, _⟩
      · exact h1 _ (by omega) e
      · exact h1 hJ
      · rw [hk] at e
        have : -(k : ℤ) = (n : ℤ) + 1 := by exact_mod_cast e
        omega
    · exact other J hJI _ e
  exact ⟨hn, hd, div_ne_zero (prod_ne_zero_iff.mpr fun J hJ => pow_ne_zero _ (Complex.Gamma_ne_zero (hn J hJ)))
    (prod_ne_zero_iff.mpr fun J hJ => pow_ne_zero _ (Complex.Gamma_ne_zero (hd J hJ)))⟩

/-- Section 5.5: for at least three dimensions a bilinear form invariant under rotations is a multiple of the scalar product. -/
theorem invariant_form {n : ℕ} (hn : 3 ≤ n) (B : Matrix (Fin n) (Fin n) ℂ)
    (h : ∀ Q : Matrix (Fin n) (Fin n) ℂ, Q.transpose * Q = 1 → Q.det = 1 → Q.transpose * B * Q = B) :
    ∃ c : ℂ, B = c • (1 : Matrix (Fin n) (Fin n) ℂ) := by
  have third : ∀ i j : Fin n, ∃ k, k ≠ i ∧ k ≠ j := by
    intro i j
    by_contra hc
    push Not at hc
    have : (univ : Finset (Fin n)) ⊆ {i, j} := fun k _ => by
      by_cases hk : k = i
      · simp [hk]
      · simp [hc k hk]
    have := (card_le_card this).trans card_le_two
    simp at this; omega
  have off : ∀ i j, i ≠ j → B i j = 0 := by
    intro i j hij
    obtain ⟨k, hki, hkj⟩ := third i j
    let e : Fin n → ℂ := fun l => if l = i ∨ l = k then -1 else 1
    have he : ∀ l, e l * e l = 1 := fun l => by simp only [e]; split_ifs <;> norm_num
    have := h (Matrix.diagonal e) (by rw [Matrix.diagonal_transpose, Matrix.diagonal_mul_diagonal]; simp [he]) (by
      rw [Matrix.det_diagonal]
      have : ∀ l, e l = (if l = i then -1 else 1) * (if l = k then -1 else 1) := fun l => by
        simp only [e]
        by_cases a : l = i
        · subst a; simp [Ne.symm hki]
        · simp [a]
      rw [prod_congr rfl fun l _ => this l, prod_mul_distrib, prod_ite_eq', prod_ite_eq']; simp)
    have := congrFun (congrFun this i) j
    rw [Matrix.diagonal_transpose, Matrix.mul_diagonal, Matrix.diagonal_mul] at this
    simp only [e, true_or, if_true, Ne.symm hij, Ne.symm hkj, or_self, if_false] at this
    linear_combination (-1 / 2 : ℂ) * this
  have diag : ∀ i j, B i i = B j j := by
    intro i j
    by_cases hij : i = j
    · rw [hij]
    obtain ⟨k, hki, hkj⟩ := third i j
    let p := Equiv.swap i j
    let e : Fin n → ℂ := fun l => if l = k then -1 else 1
    have he : ∀ l, e l * e l = 1 := fun l => by simp only [e]; split_ifs <;> norm_num
    let P : Matrix (Fin n) (Fin n) ℂ := p.permMatrix ℂ
    have hP : P.transpose * P = 1 := by
      simp only [P, Matrix.transpose_permMatrix, ← Matrix.permMatrix_mul]; simp
    have hQ := h (P * Matrix.diagonal e) (by
        rw [Matrix.transpose_mul, Matrix.diagonal_transpose, Matrix.mul_assoc, ← Matrix.mul_assoc P.transpose, hP, Matrix.one_mul,
          Matrix.diagonal_mul_diagonal]; simp [he])
      (by rw [Matrix.det_mul, Matrix.det_permutation, Matrix.det_diagonal, Equiv.Perm.sign_swap hij, prod_ite_eq']; simp)
    have := congrFun (congrFun hQ i) i
    rw [Matrix.transpose_mul, Matrix.diagonal_transpose] at this
    simp only [Matrix.mul_assoc, Matrix.diagonal_mul] at this
    rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, Matrix.mul_diagonal] at this
    have hB : (P.transpose * B * P) i i = B j j := by
      simp only [P, Matrix.transpose_permMatrix, Matrix.mul_apply, Equiv.Perm.permMatrix, PEquiv.toMatrix_apply]
      simp [p, Equiv.swap_apply_def]
      rw [sum_eq_single j]
      · simp
      · intro x _ hx
        by_cases hxi : x = i
        · simp [hxi, Ne.symm hij]
        · simp [hxi, hx]
      · simp
    rw [hB] at this
    simpa [e, Ne.symm hki] using this.symm
  refine ⟨B ⟨0, by omega⟩ ⟨0, by omega⟩, ?_⟩
  ext i j
  by_cases hij : i = j
  · subst hij; simpa using diag i _
  · simp [hij, off i j hij]

/-- Section 5.5: an amplitude that pairs leg 1 with leg 3 and also with leg 4 through injective maps vanishes. -/
theorem rigid {E₁ E₃ E₄ : Type*} [AddCommGroup E₁] [Module ℂ E₁] [AddCommGroup E₃] [Module ℂ E₃] [AddCommGroup E₄] [Module ℂ E₄]
    [FiniteDimensional ℂ E₃] (dim : 2 ≤ Module.finrank ℂ E₃) (R : E₃ →ₗ[ℂ] E₁ →ₗ[ℂ] ℂ) (hR : Function.Injective R)
    (R' : E₄ →ₗ[ℂ] E₁ →ₗ[ℂ] ℂ) (Δ : E₁ → E₃ → E₄ → ℂ) (g : E₄ → ℂ) (g' : E₃ → ℂ)
    (h : ∀ a b c, Δ a b c = R b a * g c) (h' : ∀ a b c, Δ a b c = R' c a * g' b) : ∀ a b c, Δ a b c = 0 := by
  intro a b c
  by_cases hg : g c = 0
  · rw [h, hg, mul_zero]
  exfalso
  have hb : ∀ x, R x = (g' x / g c) • R' c := fun x => by
    ext y
    have := (h y x c).symm.trans (h' y x c)
    simp only [LinearMap.smul_apply, smul_eq_mul]
    field_simp
    linear_combination this
  have hle : LinearMap.range R ≤ Submodule.span ℂ {R' c} := by
    rintro _ ⟨x, rfl⟩
    rw [hb x]
    exact Submodule.smul_mem _ _ (Submodule.mem_span_singleton_self _)
  have h1 := Submodule.finrank_mono hle
  rw [LinearMap.finrank_range_of_inj hR] at h1
  have h2 := finrank_span_le_card (R := ℂ) ({R' c} : Set (E₁ →ₗ[ℂ] ℂ))
  simp only [Set.toFinset_singleton, card_singleton] at h2
  omega

end Gluon
