/-
Algebraic steps on root systems, ranks and lattices. Lean 4 with Mathlib v4.37.1; check with `lake env lean Rank.lean`.
-/
import Mathlib.Tactic
import Mathlib.Analysis.Complex.Polynomial.Basic
import Mathlib.Analysis.PSeries

open Finset

/-- ZZ, step 5: the algebra of so(N,k), a symmetric gradient and no singlet vertex fix t = (10 - k)/4. `Xu`, `Xv` are derivatives contracted with u, v, `J` rotates hatted indices, `F` = F(u^4), `Fv` = F(v u^3). -/
theorem zz_closure {V : Type*} [AddCommGroup V] [Module ℝ V] {k : ℕ}
    (Xu Xv : Fin k → V →ₗ[ℝ] V) (Juv : V →ₗ[ℝ] V) (J : Fin k → Fin k → V →ₗ[ℝ] V) (t : ℝ) (F Fv : V)
    (huu : ∀ a b x, Xu a (Xu b x) = Xu b (Xu a x))
    (huv : ∀ a c x, Xu a (Xv c x) = Xv c (Xu a x) + (1 / 4 : ℝ) • ((if a = c then Juv x else 0) + J a c x))
    (grad : ∀ a, Xv a F = Xu a Fv)
    (vertex : ∑ a, Xu a (Xu a F) = 0)
    (ht : ∑ a, Xu a (Xu a Fv) = t • F)
    (hJF : Juv F = (4 : ℝ) • F) (hJG : ∀ a, Juv (Xu a F) = (5 : ℝ) • Xu a F)
    (hatF : ∀ a c, J a c F = 0)
    (hatG : ∀ a c d, J a c (Xu d F) = (if c = d then Xu a F else 0) - (if a = d then Xu c F else 0)) (c : Fin k) :
    (t - (10 - k) / 4) • Xu c F = 0 := by
  have term : ∀ a, Xu c (Xu a (Xu a Fv)) =
      Xv c (Xu a (Xu a F)) + ((if a = c then (10 / 4 : ℝ) • Xu c F else 0) - (1 / 4 : ℝ) • Xu c F) := by
    intro a
    rw [huu c a, huu c a, ← grad c, huv a c F, map_add, huv a c (Xu a F), hatF, hatG, hJF, hJG]
    by_cases h : a = c
    · subst h
      simp only [if_true, map_smul, add_zero]
      module
    · simp only [h, Ne.symm h, if_true, if_false, map_zero, smul_zero, add_zero]
      module
  have h : t • Xu c F = Xv c (∑ a, Xu a (Xu a F)) + ((10 / 4 : ℝ) • Xu c F - (k : ℝ) • (1 / 4 : ℝ) • Xu c F) := by
    rw [← map_smul, ← ht, map_sum, map_sum, sum_congr rfl fun a _ => term a, sum_add_distrib, sum_sub_distrib]
    simp [← Nat.cast_smul_eq_nsmul ℝ]
  rw [vertex, map_zero, zero_add] at h
  rw [sub_smul, h]
  module

/-- ZZ, step 5: with t the symmetry relations leave the known coefficients. -/
theorem zz_coefficients (k α β γ : ℝ) (h1 : α = γ / 6 - k / 4) (h2 : β = 4 * γ / 3 - k)
    (h3 : α + β / 2 + k / 2 = (10 - k) / 4) : α = (2 - k) / 4 ∧ β = 4 - k ∧ γ = 3 := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/-- SS', Lemma 3: the sum over pairs in terms of power sums. Each pair i, j occurs twice, hence B/2. -/
theorem pair_sum {N : ℕ} (x : Fin N → ℂ) :
    ∑ i, ∑ j, (if i = j then 0 else (x i + x j) ^ 6 + (x i - x j) ^ 6) =
      (4 * N - 64) * ∑ i, x i ^ 6 + 60 * (∑ i, x i ^ 4) * ∑ i, x i ^ 2 := by
  have h : ∀ i j, (if i = j then 0 else (x i + x j) ^ 6 + (x i - x j) ^ 6) =
      2 * x i ^ 6 + 2 * x j ^ 6 + 30 * (x i ^ 4 * x j ^ 2) + 30 * (x i ^ 2 * x j ^ 4) - (if i = j then 64 * x i ^ 6 else 0) := by
    intro i j
    split_ifs with e
    · subst e; ring
    · ring
  simp only [h, sum_sub_distrib, sum_add_distrib, ← mul_sum, ← sum_mul, sum_const, card_univ, Fintype.card_fin, sum_ite_eq, mem_univ, if_true, nsmul_eq_mul]
  ring

/-- SS', Lemma 3 for D, B, C, BC of rank N ≥ 3: weights A on e_i and B on e_i ± e_j vanish on null vectors only if A = (32 - 2N) B. -/
theorem rank_relation {n : ℕ} (A B : ℂ)
    (h : ∀ x : Fin (n + 3) → ℂ, ∑ i, x i ^ 2 = 0 →
      A * ∑ i, x i ^ 6 + B / 2 * ∑ i, ∑ j, (if i = j then 0 else (x i + x j) ^ 6 + (x i - x j) ^ 6) = 0) :
    A = (32 - 2 * (n + 3 : ℕ)) * B := by
  let x : Fin (n + 3) → ℂ := Fin.cons 3 (Fin.cons 4 (Fin.cons (5 * Complex.I) 0))
  have s2 : ∑ i, x i ^ 2 = 0 := by
    simp [x, Fin.sum_univ_succ, mul_pow, Complex.I_sq]; norm_num
  have s6 : ∑ i, x i ^ 6 = -10800 := by
    have : Complex.I ^ 6 = -1 := by rw [show 6 = 2 * 3 by rfl, pow_mul, Complex.I_sq]; norm_num
    simp [x, Fin.sum_univ_succ, mul_pow, this]; norm_num
  have := h x s2
  rw [pair_sum, s2, s6] at this
  linear_combination (-1 / 10800 : ℂ) * this

/-- SS', Lemma 3, type A: the sum over all roots in terms of power sums. -/
theorem root_sum_a {N : ℕ} (x : Fin N → ℂ) :
    ∑ i, ∑ j, (x i - x j) ^ 6 = 2 * (N * ∑ i, x i ^ 6 - 6 * (∑ i, x i ^ 5) * ∑ i, x i +
      15 * (∑ i, x i ^ 4) * ∑ i, x i ^ 2 - 10 * (∑ i, x i ^ 3) ^ 2) := by
  have h : ∀ i j, (x i - x j) ^ 6 = x i ^ 6 - 6 * (x i ^ 5 * x j) + 15 * (x i ^ 4 * x j ^ 2) - 20 * (x i ^ 3 * x j ^ 3) +
      15 * (x i ^ 2 * x j ^ 4) - 6 * (x i * x j ^ 5) + x j ^ 6 := fun i j => by ring
  simp only [h, sum_sub_distrib, sum_add_distrib, ← mul_sum, ← sum_mul, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul]
  ring

/-- SS', Lemma 3: no root system of type A and rank at least 2 satisfies the averaged equation. -/
theorem no_type_a (n : ℕ) : ∃ x : Fin (n + 3) → ℂ, ∑ i, x i = 0 ∧ ∑ i, x i ^ 2 = 0 ∧ ∑ i, ∑ j, (x i - x j) ^ 6 ≠ 0 := by
  obtain ⟨w, hw⟩ : ∃ w : ℂ, w ^ 2 + w + 1 = 0 := by
    refine ⟨(-1 + (Real.sqrt 3 : ℂ) * Complex.I) / 2, ?_⟩
    have h : ((Real.sqrt 3 : ℝ) : ℂ) ^ 2 = 3 := by rw [← Complex.ofReal_pow, Real.sq_sqrt (by norm_num)]; norm_num
    linear_combination (Complex.I ^ 2 / 4) * h + (3 / 4) * Complex.I_sq
  have w3 : w ^ 3 = 1 := by linear_combination (w - 1) * hw
  by_cases hn : n < 3
  · let x : Fin (n + 3) → ℂ := Fin.cons 1 (Fin.cons w (Fin.cons (w ^ 2) 0))
    have s : ∀ k, 0 < k → ∑ i, x i ^ k = 1 + w ^ k + (w ^ 2) ^ k := fun k hk => by
      simp [x, Fin.sum_univ_succ, hk.ne']; ring
    have s1 : ∑ i, x i = 0 := by simpa using (s 1 one_pos).trans (by linear_combination hw)
    have s2 : ∑ i, x i ^ 2 = 0 := (s 2 two_pos).trans (by linear_combination hw + w * w3)
    have s3 : ∑ i, x i ^ 3 = 3 := (s 3 (by norm_num)).trans (by linear_combination (w ^ 3 + 2) * w3)
    have s6 : ∑ i, x i ^ 6 = 3 := (s 6 (by norm_num)).trans (by linear_combination (w ^ 9 + w ^ 6 + 2 * w ^ 3 + 2) * w3)
    refine ⟨x, s1, s2, ?_⟩
    rw [root_sum_a, s1, s2, s3, s6]
    interval_cases n <;> norm_num
  · obtain ⟨m, rfl⟩ : ∃ m, n = m + 3 := ⟨n - 3, by omega⟩
    let x : Fin (m + 3 + 3) → ℂ := Fin.cons 1 (Fin.cons (-1) (Fin.cons w (Fin.cons (-w) (Fin.cons (w ^ 2) (Fin.cons (-w ^ 2) 0)))))
    have s : ∀ k, 0 < k → ∑ i, x i ^ k = 1 + (-1) ^ k + w ^ k + (-w) ^ k + (w ^ 2) ^ k + (-w ^ 2) ^ k := fun k hk => by
      simp [x, Fin.sum_univ_succ, hk.ne']; ring
    have s1 : ∑ i, x i = 0 := by simpa using (s 1 one_pos).trans (by ring)
    have s2 : ∑ i, x i ^ 2 = 0 := (s 2 two_pos).trans (by linear_combination 2 * hw + 2 * w * w3)
    have s3 : ∑ i, x i ^ 3 = 0 := (s 3 (by norm_num)).trans (by ring)
    have s6 : ∑ i, x i ^ 6 = 6 := (s 6 (by norm_num)).trans (by linear_combination 2 * (w ^ 9 + w ^ 6 + 2 * w ^ 3 + 2) * w3)
    refine ⟨x, s1, s2, ?_⟩
    rw [root_sum_a, s1, s2, s3, s6]
    have : ((m + 3 + 3 : ℕ) : ℂ) ≠ 0 := by exact_mod_cast (by omega : m + 3 + 3 ≠ 0)
    simpa using this

/-- All lists of length `n` with entries from `l`. -/
def grid (l : List ℤ) : ℕ → List (List ℤ)
  | 0 => [[]]
  | n + 1 => (grid l n).flatMap fun v => l.map (· :: v)

/-- The scalar product of two lists. -/
def dot : List ℤ → List ℤ → ℤ
  | a :: u, b :: v => a * b + dot u v
  | _, _ => 0

/-- The roots of E8, multiplied by 2. -/
def e8 : List (List ℤ) := (grid [1, -1] 8).filter (fun v => v.prod = 1) ++ (grid [0, 2, -2] 8).filter fun v => dot v v = 8

/-- The roots of E7 and of E6: those of E8 orthogonal to one root, or to two with angle 120°. -/
def e7 : List (List ℤ) := e8.filter fun r => dot r [0, 0, 0, 0, 0, 0, 2, 2] = 0
def e6 : List (List ℤ) := e7.filter fun r => dot r [0, 0, 0, 0, 0, 2, -2, 0] = 0

/-- Imaginary part of the sum of `(r · (u + i v)) ^ 6` over a list of roots. -/
def imSix (R : List (List ℤ)) (u v : List ℤ) : ℤ :=
  (R.map fun r => 6 * dot r u ^ 5 * dot r v - 20 * dot r u ^ 3 * dot r v ^ 3 + 6 * dot r u * dot r v ^ 5).sum

def nullU : List ℤ := [-1, -1, -1, -1, -1, -1, -1, 1]
def nullV : List ℤ := [-1, -1, -1, -1, 1, 1, 1, -1]

/-- SS', Lemma 3: E7 and E6 do not satisfy the averaged equation. The null vector `nullU + i nullV` lies in both spaces. -/
theorem no_e7_e6 : e8.length = 240 ∧ e7.length = 126 ∧ e6.length = 72 ∧
    dot nullU nullU = dot nullV nullV ∧ dot nullU nullV = 0 ∧
    (∀ n ∈ [[0, 0, 0, 0, 0, 0, 2, 2], [0, 0, 0, 0, 0, 2, -2, 0]], dot nullU n = 0 ∧ dot nullV n = 0) ∧
    imSix e7 nullU nullV ≠ 0 ∧ imSix e6 nullU nullV ≠ 0 := by
  decide +kernel

/-- SS', Lemma 3: positive weights give rank at most 16, and rank 16 only without weights on e_i. -/
theorem rank_le_sixteen {N : ℕ} {A B : ℝ} (hA : 0 ≤ A) (hB : 0 < B) (h : A = (32 - 2 * N) * B) : N ≤ 16 ∧ (N = 16 → A = 0) := by
  constructor
  · by_contra hN
    have : (17 : ℝ) ≤ N := by exact_mod_cast not_le.mp hN
    nlinarith
  · rintro rfl
    rw [h]; norm_num

/-- TT in nine and eight dimensions: the ranks N ≥ 3 allowed by 2N + s + 2^(6-k) p = 32 with p + s ≤ 2^k. -/
theorem tt_ranks {N p s : ℕ} (hN : 3 ≤ N) :
    (p + s ≤ 2 → 2 * N + s + 32 * p = 32 → N = 15 ∨ N = 16) ∧
    (p + s ≤ 4 → 2 * N + s + 16 * p = 32 → N = 7 ∨ N = 8 ∨ N = 14 ∨ N = 15 ∨ N = 16) := by
  omega

/-- XX, step 3: the determinant ℓ^4 = 1 fixes the scale. -/
theorem xx_scale {l : ℚ} (h : 0 < l) (h4 : l ^ 4 = 1) : l = 1 :=
  (pow_eq_one_iff_of_nonneg h.le (by norm_num)).mp h4

/-- YY, Part 1, step 3: for m ≥ 5 a vector of norm 2 in w^⊥ has α = 0. -/
theorem yy_no_new_roots {q m : ℝ} {α : ℤ} (hq : 0 ≤ q) (hm : 5 ≤ m) (h : q + (α : ℝ) ^ 2 * m / 2 = 2) : α = 0 := by
  by_contra h0
  have h1 : 0 < α ^ 2 := by positivity
  have : (1 : ℝ) ≤ (α : ℝ) ^ 2 := by exact_mod_cast h1
  nlinarith

/-- YY, Part 2, step 1: 5 divides the index n_E for one length (norm 2, 8, 1/2) and for both lengths. -/
theorem yy_five_dvd {nE n : ℕ} :
    (15 * n = 8 * nE → 5 ∣ nE) ∧ (15 * n = 512 * nE → 5 ∣ nE) ∧ (15 * (8 * n) = nE → 5 ∣ nE) ∧
    (15 * (8 * n) = 33 * nE → 5 ∣ nE) ∧ (15 * (8 * n) = 64 * 33 * nE → 5 ∣ nE) := by
  omega

/-- YY, Part 2, step 3: the dimension count modulo 5, in d = 9 and for N_V = 11 in d = 8. -/
theorem yy_dimensions {n r : ℕ} :
    (8 ≤ n - 2 → n + 2 * r ≤ 11 → r = 0 ∧ (n = 10 ∨ n = 11)) ∧
    (8 ≤ n - 4 → n + 2 * r ≤ 13 → r = 0 ∧ (n = 12 ∨ n = 13)) := by
  omega
