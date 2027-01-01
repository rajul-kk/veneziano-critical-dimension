/-
The powers of z in the uniqueness proof of the gluon paper. Lean 4 with Mathlib v4.37.1; check with `lake env lean Laurent.lean`.
-/
module

public import Mathlib.Analysis.Calculus.FDeriv.Pow
public import Mathlib.Analysis.Complex.Liouville
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Topology.Algebra.Polynomial

open Finset Metric

public section

namespace Gluon

/-- The step from `z ^ (N + 1) * f z` being a polynomial to a bound on its degree by growth along the positive axis. -/
theorem degree_of_ray {p : Polynomial ℂ} {m : ℕ} {γ : ℝ} (hγ : γ < m + 1)
    (h : (fun x : ℝ => p.eval (x : ℂ)) =O[Filter.atTop] fun x : ℝ => x ^ γ) : p.natDegree ≤ m := by
  by_contra hc
  push Not at hc
  have hp : p ≠ 0 := by rintro rfl; simp at hc
  have inv : Filter.Tendsto (fun x : ℝ => ((x : ℂ))⁻¹) Filter.atTop (nhds 0) := by
    have := (Complex.continuous_ofReal.tendsto 0).comp tendsto_inv_atTop_zero
    simpa [Function.comp_def] using this
  have l1 : Filter.Tendsto (fun x : ℝ => p.reverse.eval ((x : ℂ))⁻¹) Filter.atTop (nhds p.leadingCoeff) := by
    have := (p.reverse.continuous.tendsto 0).comp inv
    rwa [← Polynomial.coeff_zero_eq_eval_zero, Polynomial.coeff_zero_reverse] at this
  have l2 : (fun x : ℝ => p.reverse.eval ((x : ℂ))⁻¹) =O[Filter.atTop] fun x : ℝ => x ^ (γ - p.natDegree) := by
    have hinv : (fun x : ℝ => ((x : ℂ) ^ p.natDegree)⁻¹) =O[Filter.atTop] fun x : ℝ => x ^ (-(p.natDegree : ℝ)) := by
      refine Asymptotics.IsBigO.of_bound 1 ?_
      filter_upwards [Filter.eventually_gt_atTop 0] with x hx
      rw [Real.rpow_neg hx.le, Real.rpow_natCast]
      simp
    refine (h.mul hinv).congr' ?_ ?_
    · filter_upwards [Filter.eventually_gt_atTop 0] with x hx
      have hx' : (x : ℂ) ≠ 0 := by exact_mod_cast hx.ne'
      letI : Invertible (x : ℂ) := invertibleOfNonzero hx'
      have := Polynomial.eval₂_reverse_mul_pow (RingHom.id ℂ) (x : ℂ) p
      simp only [invOf_eq_inv, Polynomial.eval₂_id] at this
      rw [← this]
      field_simp
    · filter_upwards [Filter.eventually_gt_atTop 0] with x hx
      rw [← Real.rpow_add hx, sub_eq_add_neg]
  have l3 : Filter.Tendsto (fun x : ℝ => x ^ (γ - p.natDegree)) Filter.atTop (nhds 0) := by
    have : (m : ℝ) + 1 ≤ p.natDegree := by exact_mod_cast hc
    have := tendsto_rpow_neg_atTop (y := p.natDegree - γ) (by linarith)
    simpa using this
  exact hp (Polynomial.leadingCoeff_eq_zero.mp (tendsto_nhds_unique l1 (l2.trans_tendsto l3)))

/-- One side of `laurent`: `f` is a polynomial of degree at most `N + 2` over `z ^ (N + 1)`. -/
theorem laurent_side {f : ℂ → ℂ} {N : ℕ} {β : ℝ} (hβ : β < 2) (hf : DifferentiableOn ℂ f {0}ᶜ)
    (hi : f =O[Bornology.cobounded ℂ] (· ^ N)) (h0 : f =O[nhdsWithin 0 {0}ᶜ] fun z => z⁻¹ ^ N)
    (ray : (fun x : ℝ => f x) =O[Filter.atTop] fun x : ℝ => x ^ β) :
    ∃ p : Polynomial ℂ, p.natDegree ≤ N + 2 ∧ ∀ z, z ^ (N + 1) * f z = p.eval z := by
  have hc : ContinuousAt (fun z => z ^ (N + 1) * f z) 0 := by
    rw [← continuousWithinAt_compl_self]
    have b : (fun z : ℂ => z ^ (N + 1) * f z) =O[nhdsWithin 0 {0}ᶜ] fun z => z := by
      refine ((Asymptotics.isBigO_refl (fun z : ℂ => z ^ (N + 1)) _).mul h0).congr' (by rfl) ?_
      filter_upwards [self_mem_nhdsWithin] with z hz
      have : z ≠ 0 := hz
      change z ^ (N + 1) * z⁻¹ ^ N = z
      rw [pow_succ', mul_assoc, ← mul_pow, mul_inv_cancel₀ this, one_pow, mul_one]
    have t : Filter.Tendsto (fun z : ℂ => z) (nhdsWithin 0 {0}ᶜ) (nhds 0) := Filter.tendsto_id.mono_left nhdsWithin_le_nhds
    simpa [ContinuousWithinAt] using b.trans_tendsto t
  have hd : Differentiable ℂ fun z => z ^ (N + 1) * f z := by
    have off : ∀ z : ℂ, z ≠ 0 → DifferentiableAt ℂ (fun z => z ^ (N + 1) * f z) z := fun z hz =>
      (differentiableAt_pow (N + 1)).fun_mul (hf.differentiableAt (isOpen_compl_singleton.mem_nhds hz))
    intro z
    by_cases hz : z = 0
    · subst hz
      exact (Complex.hasFPowerSeriesOnBall_of_differentiable_off_countable (R := 1) (Set.countable_singleton (0 : ℂ))
        (fun w _ => by
          by_cases hw : w = 0
          · subst hw; exact hc.continuousWithinAt
          · exact (off w hw).continuousAt.continuousWithinAt)
        (fun w hw => off w hw.2) one_pos).analyticAt.differentiableAt
    · exact off z hz
  obtain ⟨p, -, hp⟩ := hd.exists_eq_polynomial_eval_of_isBigO_pow (n := N + 1 + N)
    (((Asymptotics.isBigO_refl (fun z : ℂ => z ^ (N + 1)) _).mul hi).congr_right fun z => (pow_add z _ _).symm)
  refine ⟨p, degree_of_ray (γ := (N + 1 : ℕ) + β) (by push_cast; linarith) ?_, fun z => congrFun hp z⟩
  have pw : (fun x : ℝ => (x : ℂ) ^ (N + 1)) =O[Filter.atTop] fun x : ℝ => x ^ ((N + 1 : ℕ) : ℝ) := by
    refine Asymptotics.IsBigO.of_bound 1 (Filter.Eventually.of_forall fun x => ?_)
    rw [Real.rpow_natCast]; simp
  refine (pw.mul ray).congr' (Filter.Eventually.of_forall fun x => congrFun hp x) ?_
  filter_upwards [Filter.eventually_gt_atTop 0] with x hx
  rw [Real.rpow_add hx]

/-- Section 5.4: a function on `ℂ \ {0}`, bounded by powers at `0` and `∞` and by a power below 2 along the positive axis in both directions, has only the powers `z⁻¹, 1, z`. -/
theorem laurent {f : ℂ → ℂ} {N : ℕ} {β : ℝ} (hβ : β < 2) (hf : DifferentiableOn ℂ f {0}ᶜ)
    (hi : f =O[Bornology.cobounded ℂ] (· ^ N)) (h0 : f =O[nhdsWithin 0 {0}ᶜ] fun z => z⁻¹ ^ N)
    (ray : (fun x : ℝ => f x) =O[Filter.atTop] fun x : ℝ => x ^ β)
    (ray' : (fun x : ℝ => f (x : ℂ)⁻¹) =O[Filter.atTop] fun x : ℝ => x ^ β) :
    ∃ a b c : ℂ, ∀ z ≠ 0, f z = a * z⁻¹ + b + c * z := by
  obtain ⟨p, hp, ep⟩ := laurent_side hβ hf hi h0 ray
  obtain ⟨q, hq, eq⟩ := laurent_side (f := fun z => f z⁻¹) (N := N) hβ
    (hf.comp (differentiableOn_inv.mono fun z hz => hz) fun z hz => inv_ne_zero hz)
    (by simpa [Function.comp_def] using h0.comp_tendsto Filter.tendsto_inv₀_cobounded')
    (hi.comp_tendsto Filter.tendsto_inv₀_nhdsNE_zero) ray'
  have e : Polynomial.X ^ (N + 2) * p = Polynomial.X ^ (N + 2) * (Polynomial.X ^ N * q.reflect (N + 2)) := by
    refine Polynomial.eq_of_infinite_eval_eq _ _ ((Set.finite_singleton (0 : ℂ)).infinite_compl.mono fun z hz => ?_)
    have hz : z ≠ 0 := hz
    have h1 := ep z
    have h2 := eq z⁻¹
    simp only [inv_inv] at h2
    have r' : (q.reflect (N + 2)).eval z = z ^ (N + 2) * q.eval z⁻¹ := by
      letI : Invertible z⁻¹ := invertibleOfNonzero (inv_ne_zero hz)
      have r := Polynomial.eval₂_reflect_mul_pow (RingHom.id ℂ) z⁻¹ (N + 2) q hq
      simp only [invOf_eq_inv, inv_inv, Polynomial.eval₂_id] at r
      rw [← r, mul_left_comm, ← mul_pow, mul_inv_cancel₀ hz, one_pow, mul_one]
    simp only [Set.mem_setOf_eq, Polynomial.eval_mul, Polynomial.eval_pow, Polynomial.eval_X]
    rw [r', ← h1, ← h2]
    have k : z ^ (N + 2) * z⁻¹ ^ (N + 1) = z := by
      have : z ^ (N + 2) = z ^ (N + 1) * z := pow_succ z (N + 1)
      rw [this, inv_pow, mul_right_comm, mul_inv_cancel₀ (pow_ne_zero _ hz), one_mul]
    generalize z⁻¹ ^ (N + 1) = w at k ⊢
    linear_combination (-(z ^ (N + 2) * z ^ N * f z)) * k
  have e' := mul_left_cancel₀ (pow_ne_zero _ Polynomial.X_ne_zero) e
  set s := q.reflect (N + 2) with hs
  have ds : s.natDegree ≤ 2 := by
    by_cases h : s = 0
    · simp [h]
    rw [e', Polynomial.natDegree_X_pow_mul _ h] at hp
    omega
  refine ⟨s.coeff 0, s.coeff 1, s.coeff 2, fun z hz => ?_⟩
  have h1 := ep z
  rw [e', Polynomial.eval_mul, Polynomial.eval_pow, Polynomial.eval_X, Polynomial.eval_eq_sum_range' (n := 3) (by omega)] at h1
  simp only [sum_range_succ, sum_range_zero] at h1
  refine mul_left_cancel₀ (pow_ne_zero (N + 1) hz) ?_
  rw [h1]
  field_simp
  ring

end Gluon
