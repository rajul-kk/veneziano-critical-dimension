/-
Steps of the gluon paper that are pure algebra: four points, the slots, the soft limit, D = 4, and trees with four legs. Lean 4 with Mathlib v4.37.1; check with `lake env lean Relations.lean`.
-/
module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
public import Mathlib.LinearAlgebra.Matrix.SpecialLinearGroup
public import Mathlib.LinearAlgebra.Matrix.Transvection
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.FinCases
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Module
public import Mathlib.Tactic.NoncommRing

open Finset

public section

namespace Gluon

/-- Theorem 3.1, step 4: the relation of leg 1 at four points gives the ratios `x₁ : x₂ : x₃ = u : -v : 1`. -/
theorem four_point_ratios {V : Type*} [AddCommGroup V] [Module ℂ V] {r r' r'' : V} (hr : LinearIndependent ℂ ![r, r'])
    {u v x₁ x₂ x₃ : ℂ} (h : r'' = -u • r + v • r') (hx : x₁ • r + x₂ • r' + x₃ • r'' = 0) : x₁ = u * x₃ ∧ x₂ = -v * x₃ := by
  rw [LinearIndependent.pair_iff] at hr
  obtain ⟨h1, h2⟩ := hr (x₁ - u * x₃) (x₂ + v * x₃) (by rw [← hx, h]; module)
  exact ⟨by linear_combination h1, by linear_combination h2⟩

/-- Theorem 3.1, step 5: a `u` that factorises and has `u σ τ * u τ σ = 1` is `φ τ / φ σ`, if the product around five slots is `1`. -/
theorem u_ratio (u : ℂ → ℂ → ℂ) (U : Set ℂ)
    (fac : ∀ b ∈ U, ∀ b₀ ∈ U, ∀ c ∈ U, ∀ c₀ ∈ U, u b c * u b₀ c₀ = u b c₀ * u b₀ c)
    (sym : ∀ σ ∈ U, ∀ τ ∈ U, u σ τ * u τ σ = 1) (s : Fin 5 → ℂ) (hs : ∀ i, s i ∈ U)
    (five : u (s 0) (s 1) * u (s 1) (s 2) * u (s 2) (s 3) * u (s 3) (s 4) * u (s 4) (s 0) = 1) :
    ∃ φ : ℂ → ℂ, ∀ σ ∈ U, φ σ ≠ 0 ∧ ∀ τ ∈ U, u σ τ = φ τ / φ σ := by
  set o := s 0
  have ho : o ∈ U := hs 0
  have ne : ∀ σ ∈ U, u o σ ≠ 0 := fun σ hσ h => by simpa [h] using sym o ho σ hσ
  have key : ∀ σ ∈ U, ∀ τ ∈ U, u σ τ * u o σ = u o o * u o τ := fun σ hσ τ hτ => by
    linear_combination (u o o * u o σ) * fac σ hσ o ho τ hτ o ho + (u o o * u o τ) * sym σ hσ o ho -
      (u σ τ * u o σ) * sym o ho o ho
  have one : u o o = 1 := by
    have k := fun i j => key (s i) (hs i) (s j) (hs j)
    have sq := sym o ho o ho
    have n := fun i => ne (s i) (hs i)
    have e : (u (s 0) (s 1) * u (s 1) (s 2) * u (s 2) (s 3) * u (s 3) (s 4) * u (s 4) (s 0)) *
        (u o (s 0) * u o (s 1) * u o (s 2) * u o (s 3) * u o (s 4)) =
        u o o ^ 5 * (u o (s 0) * u o (s 1) * u o (s 2) * u o (s 3) * u o (s 4)) := by
      calc _ = (u (s 0) (s 1) * u o (s 0)) * (u (s 1) (s 2) * u o (s 1)) * (u (s 2) (s 3) * u o (s 2)) *
            (u (s 3) (s 4) * u o (s 3)) * (u (s 4) (s 0) * u o (s 4)) := by ring
        _ = _ := by rw [k 0 1, k 1 2, k 2 3, k 3 4, k 4 0]; ring
    have p : u o o ^ 5 = 1 := by
      rw [five] at e
      exact (mul_right_cancel₀ (by simp [n]) e).symm
    linear_combination p - (u o o ^ 3 + u o o) * sq
  refine ⟨u o, fun σ hσ => ⟨ne σ hσ, fun τ hτ => ?_⟩⟩
  rw [eq_div_iff (ne σ hσ), key σ hσ τ hτ, one, one_mul]

/-- Proposition 3.3: eliminating the third ordering from the two relations at four points. -/
theorem eliminate (κ s t x₁ x₂ x₃ : ℂ) (h1 : x₁ + Complex.cos (κ * s) * x₂ + Complex.cos (κ * (s + t)) * x₃ = 0)
    (h2 : Complex.sin (κ * s) * x₂ + Complex.sin (κ * (s + t)) * x₃ = 0) :
    Complex.sin (κ * s) * x₁ = Complex.sin (κ * t) * x₃ := by
  have e : Complex.sin (κ * t) = Complex.sin (κ * (s + t)) * Complex.cos (κ * s) - Complex.cos (κ * (s + t)) * Complex.sin (κ * s) := by
    rw [← Complex.sin_sub]; ring_nf
  rw [e]
  linear_combination Complex.sin (κ * s) * h1 - Complex.cos (κ * s) * h2

/-- The rotations of legs `1, 3` and of legs `1, 4` (indices `0, 1, 2` stand for the legs `1, 3, 4`), as matrices on the leg index. -/
def pairs : Set (Matrix.SpecialLinearGroup (Fin 3) ℂ) :=
  {g | ∃ k : Fin 3, k ≠ 0 ∧ ∀ i, g i k = (1 : Matrix (Fin 3) (Fin 3) ℂ) i k ∧ g k i = (1 : Matrix (Fin 3) (Fin 3) ℂ) k i}

/-- The elementary matrix `1 + c E i j`. -/
def elem {i j : Fin 3} (h : i ≠ j) (c : ℂ) : Matrix.SpecialLinearGroup (Fin 3) ℂ :=
  ⟨Matrix.transvection i j c, Matrix.det_transvection_of_ne i j h c⟩

/-- Section 5.6: the rotations of the two pairs generate all of `SL(3)`. -/
theorem pairs_generate : Subgroup.closure pairs = ⊤ := by
  have tr : ∀ i j : Fin 3, ∀ hij : i ≠ j, ∀ k : Fin 3, k ≠ 0 → k ≠ i → k ≠ j → ∀ c : ℂ,
      elem hij c ∈ Subgroup.closure pairs := by
    intro i j hij k hk hi hj c
    refine Subgroup.subset_closure ⟨k, hk, fun l => ?_⟩
    simp [elem, Matrix.transvection, Matrix.single_apply, hi.symm, hj.symm, Matrix.one_apply]
  have all : ∀ i j : Fin 3, ∀ hij : i ≠ j, ∀ c : ℂ, elem hij c ∈ Subgroup.closure pairs := by
    have comm : ∀ i j : Fin 3, ∀ hij : i ≠ j, ∀ hi : i ≠ 0, ∀ hj : j ≠ 0, ∀ c : ℂ,
        elem hij c = elem hi 1 *
          elem hj.symm c * elem hi (-1) *
          elem hj.symm (-c) := by
      intro i j hij hi hj c
      apply Subtype.ext
      have ring_id : ∀ A B : Matrix (Fin 3) (Fin 3) ℂ, A * A = 0 → B * B = 0 → B * A = 0 →
          (1 + A) * (1 + B) * (1 - A) * (1 - B) = 1 + A * B := by
        intro A B hA hB hBA
        have h1 : (1 + A) * (1 + B) * (1 - A) * (1 - B) = 1 + A * B - A * A - B * B - B * A + B * A * B - A * B * B - A * (B * A)
            + A * A * B + A * (B * A) * B := by noncomm_ring
        rw [h1, hA, hB, hBA, mul_assoc A B B, hB]
        simp
      have h := ring_id (Matrix.single i 0 1) (Matrix.single 0 j c) (Matrix.single_mul_single_of_ne _ _ _ _ hi.symm _)
        (Matrix.single_mul_single_of_ne _ _ _ _ hj _) (Matrix.single_mul_single_of_ne _ _ _ _ hij.symm _)
      rw [Matrix.single_mul_single_same, one_mul, sub_eq_add_neg, sub_eq_add_neg, Matrix.single_neg, Matrix.single_neg] at h
      exact h.symm
    intro i j hij c
    by_cases h : ∃ k : Fin 3, k ≠ 0 ∧ k ≠ i ∧ k ≠ j
    · obtain ⟨k, h0, h1, h2⟩ := h
      exact tr i j hij k h0 h1 h2 c
    · have row : ∀ j : Fin 3, 0 ≠ j → ∃ k : Fin 3, k ≠ 0 ∧ k ≠ 0 ∧ k ≠ j := by decide
      have col : ∀ i : Fin 3, i ≠ 0 → ∃ k : Fin 3, k ≠ 0 ∧ k ≠ i ∧ k ≠ 0 := by decide
      have hi : i ≠ 0 := by rintro rfl; exact h (row j hij)
      have hj : j ≠ 0 := by rintro rfl; exact h (col i hij)
      rw [comm i j hij hi hj c]
      exact mul_mem (mul_mem (mul_mem (tr _ _ _ j hj hij.symm hj _) (tr _ _ _ i hi hi hij _)) (tr _ _ _ j hj hij.symm hj _)) (tr _ _ _ i hi hi hij _)
  rw [eq_top_iff]
  intro M _
  have := Matrix.diagonal_transvection_induction (fun N => ∃ g ∈ Subgroup.closure pairs, (g : Matrix (Fin 3) (Fin 3) ℂ) = N) M.1 ?_ ?_ ?_
  · obtain ⟨g, hg, e⟩ := this
    rwa [← Subtype.ext e]
  · intro D hD
    rw [Matrix.det_diagonal, Fin.prod_univ_three, M.2] at hD
    have h1 : D 1 ≠ 0 := by rintro h; simp [h] at hD
    have h2 : D 2 ≠ 0 := by rintro h; simp [h] at hD
    let g₁ : Matrix.SpecialLinearGroup (Fin 3) ℂ := ⟨Matrix.diagonal ![(D 1)⁻¹, D 1, 1], by simp [Matrix.det_diagonal, Fin.prod_univ_three, h1]⟩
    let g₂ : Matrix.SpecialLinearGroup (Fin 3) ℂ := ⟨Matrix.diagonal ![(D 2)⁻¹, 1, D 2], by simp [Matrix.det_diagonal, Fin.prod_univ_three, h2]⟩
    refine ⟨g₁ * g₂, mul_mem (Subgroup.subset_closure ⟨2, by decide, fun i => ?_⟩) (Subgroup.subset_closure ⟨1, by decide, fun i => ?_⟩), ?_⟩
    · fin_cases i <;> simp [g₁] <;> exact ⟨(Matrix.one_apply_eq _).symm, (Matrix.one_apply_eq _).symm⟩
    · fin_cases i <;> simp [g₂] <;> exact ⟨(Matrix.one_apply_eq _).symm, (Matrix.one_apply_eq _).symm⟩
    · have e : (D 1)⁻¹ * (D 2)⁻¹ = D 0 := by field_simp; linear_combination -hD
      refine (Matrix.SpecialLinearGroup.coe_mul g₁ g₂).trans ((Matrix.diagonal_mul_diagonal _ _).trans (congrArg Matrix.diagonal (funext fun i => ?_)))
      match i with
      | 0 => exact e
      | 1 => exact mul_one _
      | 2 => exact one_mul _
  · intro t
    exact ⟨elem t.hij t.c, all t.i t.j t.hij t.c, rfl⟩
  · rintro A B ⟨g, hg, rfl⟩ ⟨g', hg', rfl⟩
    exact ⟨g * g', mul_mem hg hg', rfl⟩

/-- Section 5.6: if the total momentum `L * M` of three legs is not null, the helicity scaling of leg 1 is a product of rotations of the pairs `1, 3` and `1, 4`. -/
theorem scaling_in_orbit (L : Matrix (Fin 2) (Fin 3) ℂ) (M : Matrix (Fin 3) (Fin 2) ℂ) (hK : (L * M).det ≠ 0) {t : ℂ} (ht : t ≠ 0) :
    ∃ g ∈ Subgroup.closure pairs, L * g.1 = L * Matrix.diagonal ![t, 1, 1] ∧ (g⁻¹).1 * M = Matrix.diagonal ![t⁻¹, 1, 1] * M := by
  let v : Fin 3 → ℂ := ![L 0 1 * L 1 2 - L 0 2 * L 1 1, L 0 2 * L 1 0 - L 0 0 * L 1 2, L 0 0 * L 1 1 - L 0 1 * L 1 0]
  let w : Fin 3 → ℂ := ![M 1 0 * M 2 1 - M 2 0 * M 1 1, M 2 0 * M 0 1 - M 0 0 * M 2 1, M 0 0 * M 1 1 - M 1 0 * M 0 1]
  have hK' : (L * M).det = v 0 * w 0 + v 1 * w 1 + v 2 * w 2 := by
    simp [Matrix.det_fin_two, Matrix.mul_apply, Fin.sum_univ_three, v, w]; ring
  set d := (L * M).det
  let E : ℂ → Matrix (Fin 3) (Fin 3) ℂ := fun s => 1 + s • Matrix.vecMulVec v w
  have hL : ∀ s, L * E s = L := fun s => by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [E, Matrix.mul_apply, Fin.sum_univ_three, Matrix.vecMulVec_apply, v, w, Matrix.one_apply] <;> ring
  have hM : ∀ s, E s * M = M := fun s => by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [E, Matrix.mul_apply, Fin.sum_univ_three, Matrix.vecMulVec_apply, v, w, Matrix.one_apply] <;> ring
  have hE : ∀ s, (E s).det = 1 + s * d := fun s => by
    rw [hK']
    simp only [E, Matrix.det_fin_three, Matrix.add_apply, Matrix.smul_apply, Matrix.vecMulVec_apply, Matrix.one_apply, smul_eq_mul]
    simp
    ring
  let s := (t⁻¹ - 1) / d
  let g : Matrix.SpecialLinearGroup (Fin 3) ℂ := ⟨E s * Matrix.diagonal ![t, 1, 1], by
    rw [Matrix.det_mul, hE, Matrix.det_diagonal, Fin.prod_univ_three]
    simp only [s, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons]
    field_simp
    ring⟩
  refine ⟨g, by rw [pairs_generate]; trivial, by rw [← Matrix.mul_assoc, hL], ?_⟩
  have e : g.1 * (Matrix.diagonal ![t⁻¹, 1, 1] * M) = M := by
    have : Matrix.diagonal ![t, 1, 1] * Matrix.diagonal ![t⁻¹, 1, 1] = (1 : Matrix (Fin 3) (Fin 3) ℂ) := by
      rw [Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]
      congr 1; ext i; fin_cases i <;> simp [ht]
    calc _ = E s * ((Matrix.diagonal ![t, 1, 1] * Matrix.diagonal ![t⁻¹, 1, 1]) * M) := by simp only [g, Matrix.mul_assoc]
      _ = M := by rw [this, Matrix.one_mul, hM]
  have i : (g⁻¹).1 * g.1 = 1 := by
    have := congrArg Subtype.val (inv_mul_cancel g)
    simpa only [Matrix.SpecialLinearGroup.coe_mul, Matrix.SpecialLinearGroup.coe_one] using this
  calc (g⁻¹).1 * M = (g⁻¹).1 * (g.1 * (Matrix.diagonal ![t⁻¹, 1, 1] * M)) := by rw [e]
    _ = _ := by rw [← Matrix.mul_assoc, i, Matrix.one_mul]

/-- Lemma 7.4, step 5: the first relation, and the third with `X` and `X'` exchanged, give the relations with integer mass difference `δ`. -/
theorem four_leg_relations (a b c : ℂ) (δ : ℤ) (habc : a + b + c = δ) (T₁₂ T₂₁ Q Q' : ℂ) (hc : Complex.sin (Real.pi * c) ≠ 0)
    (h1 : Complex.sin (Real.pi * (a + c)) * T₁₂ = -(Complex.sin (Real.pi * c) * Q))
    (h2 : Complex.sin (Real.pi * (a + c)) * T₂₁ = -(Complex.sin (Real.pi * a) * Q'))
    (h3 : Complex.sin (Real.pi * ((c - δ) + (a - δ))) * T₁₂ = -(Complex.sin (Real.pi * (c - δ)) * Q')) :
    Complex.sin (Real.pi * b) * T₁₂ = -(Complex.sin (Real.pi * (a + b)) * Q) ∧
      Complex.sin (Real.pi * b) * T₂₁ = Complex.sin (Real.pi * a) * Q := by
  obtain ⟨ε, hε, sh⟩ : ∃ ε : ℂ, ε * ε = 1 ∧ ∀ x : ℂ, Complex.sin (Real.pi * (x - δ)) = ε * Complex.sin (Real.pi * x) := by
    have z : Complex.sin (Real.pi * δ) = 0 := by rw [mul_comm]; exact Complex.sin_int_mul_pi δ
    refine ⟨Complex.cos (Real.pi * δ), ?_, fun x => ?_⟩
    · linear_combination Complex.sin_sq_add_cos_sq (Real.pi * δ) - Complex.sin (Real.pi * δ) * z
    · rw [mul_sub, Complex.sin_sub, z]; ring
  have o : ∀ x : ℂ, Complex.sin (Real.pi * (-x)) = -Complex.sin (Real.pi * x) := fun x => by rw [mul_neg, Complex.sin_neg]
  have e1 : Complex.sin (Real.pi * b) = -(ε * Complex.sin (Real.pi * (a + c))) := by
    rw [← sh, ← o]; congr 2; linear_combination habc
  have e2 : Complex.sin (Real.pi * (a + b)) = -(ε * Complex.sin (Real.pi * c)) := by
    rw [← sh, ← o]; congr 2; linear_combination habc
  have e3 : Complex.sin (Real.pi * ((c - δ) + (a - δ))) = Complex.sin (Real.pi * (a + c)) := by
    rw [show (c - δ) + (a - δ) = (a + c - δ) - (δ : ℂ) by ring, sh, sh, ← mul_assoc, hε, one_mul]
  rw [e3, sh] at h3
  have hQ : Q = ε * Q' := mul_left_cancel₀ hc (by linear_combination h1 - h3)
  refine ⟨by rw [e1, e2]; linear_combination -ε * h1, ?_⟩
  rw [e1, hQ]; linear_combination -ε * h2

/-- Proposition 7.6 at `n = 4`: these relations give `W₄ = 0`. -/
theorem w_four (a b T₁₂ T₂₁ Q : ℂ) (hb : Complex.sin (Real.pi * b) ≠ 0)
    (h1 : Complex.sin (Real.pi * b) * T₁₂ = -(Complex.sin (Real.pi * (a + b)) * Q))
    (h2 : Complex.sin (Real.pi * b) * T₂₁ = Complex.sin (Real.pi * a) * Q) :
    T₁₂ + Complex.exp (Real.pi * b * Complex.I) * T₂₁ + Complex.exp (-(Real.pi * a) * Complex.I) * Q = 0 := by
  refine mul_left_cancel₀ hb ?_
  rw [mul_add, Complex.sin_add] at h1
  rw [Complex.exp_mul_I, Complex.exp_mul_I, Complex.cos_neg, Complex.sin_neg]
  linear_combination h1 + (Complex.cos (Real.pi * b) + Complex.sin (Real.pi * b) * Complex.I) * h2

/-- Theorem 3.1, step 6: the determinants of neighbouring slots and of next neighbours. -/
theorem slot_determinants (d : ℂ × ℂ → ℂ × ℂ → ℂ) (hd : ∀ v w, d v w = v.1 * w.2 - v.2 * w.1) (r r' : ℂ × ℂ) (u v : ℂ) :
    d r' (-u • r + v • r') = u * d r r' ∧ d r (-u • r + v • r') = v * d r r' := by
  simp only [hd, Prod.fst_add, Prod.snd_add, Prod.smul_fst, Prod.smul_snd, smul_eq_mul]
  constructor <;> ring

/-- Lemma 4.1, equation (soft): `a l` is the value with the soft leg after leg `l`, so `D x y` is the difference of the partial sums at `y` and `x`. -/
theorem soft_relation (m : ℕ) (t a : ℕ → ℂ) (ht : ∑ i ∈ range m, t i = 0)
    (h : ∑ l ∈ range m, (∑ i ∈ range (l + 1), t i) * a l = 0) (y : ℕ) :
    ∑ x ∈ range m, t x * (∑ l ∈ range y, a l - ∑ l ∈ range x, a l) = 0 := by
  have key : ∀ m, ∑ x ∈ range m, t x * ∑ l ∈ range x, a l + ∑ l ∈ range m, (∑ i ∈ range (l + 1), t i) * a l =
      (∑ i ∈ range m, t i) * ∑ l ∈ range m, a l := by
    intro m
    induction m with
    | zero => simp
    | succ m ih =>
      simp only [sum_range_succ] at ih ⊢
      linear_combination ih
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, ht, zero_mul, zero_sub, neg_eq_zero]
  linear_combination key m - h + (∑ l ∈ range m, a l) * ht

/-- Lemma 4.1 (b): if the relations of leg `i` hold for every `D x` with `x ≠ i`, equation (soft) gives them for `D i`. -/
theorem soft_transfer {ι σ : Type*} [Fintype ι] [DecidableEq ι] [Fintype σ] (t : ι → ℂ) (ω : σ → ℂ) (D : ι → σ → ℂ) (i : ι)
    (hi : t i ≠ 0) (h : ∀ s, ∑ x, t x * D x s = 0) (ha : ∀ x, x ≠ i → ∑ s, ω s * D x s = 0) : ∑ s, ω s * D i s = 0 := by
  have e : ∑ x, t x * ∑ s, ω s * D x s = 0 := by
    simp only [mul_sum]
    rw [sum_comm]
    refine sum_eq_zero fun s _ => ?_
    have := congrArg (ω s * ·) (h s)
    simp only [mul_sum, mul_zero] at this
    rw [← this]
    exact sum_congr rfl fun x _ => by ring
  rw [sum_eq_single i (fun x _ hx => by rw [ha x hx, mul_zero]) (by simp)] at e
  exact (mul_eq_zero.mp e).resolve_left hi

end Gluon
