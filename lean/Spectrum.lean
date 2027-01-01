/-
The algebra of Theorem 28 (MULTIPARTICLE.md): residue pairing fixes the level masses. Build: see Veneziano.lean.
-/
import Mathlib.Tactic
import Mathlib.Analysis.PSeries

/-- The relations of steps 1 and 2 of the proof: `R_1h = A h + B h * Y24 + C h * Y25`, `g d` the four-point residue, `ok h d` the rule that allows the collision (1,d;h). -/
structure PairingData (ok : ℕ → ℕ → Prop) (μ : ℕ → ℝ) (t : ℝ) (A B C g : ℕ → ℝ → ℝ) : Prop where
  mu0 : μ 0 = 0
  mu1 : μ 1 = 1
  mono : StrictMono μ
  B0 : ∀ y, B 0 y = -t
  C0 : ∀ y, C 0 y = 0
  swap : ∀ h f, 0 < h + f → B h (-μ f) = C f (-μ h)
  e0 : ∀ h d y, d ≤ h → ok h d → A h y - μ d * B h y = g d y
  e1 : ∀ h d y, d ≤ h → ok h d → C h y - C d y = g d y - A d y + μ h * B d y
  deg1 : ∃ a b, ∀ y, B 1 y = a + b * y
  deg2 : ∃ a b c, ∀ y, B 2 y = a + b * y + c * y ^ 2

namespace PairingData
variable {ok : ℕ → ℕ → Prop} {μ : ℕ → ℝ} {t : ℝ} {A B C g : ℕ → ℝ → ℝ}

theorem C_step (P : PairingData ok μ t A B C g) (gap : ∀ n, ok (n + 1) n ∧ ok n n) (n : ℕ) (y : ℝ) :
    C (n + 1) y = C n y + (μ (n + 1) - μ n) * B n y := by
  have h1 := P.e1 (n + 1) n y (Nat.le_succ n) (gap n).1
  have h2 := P.e0 n n y le_rfl (gap n).2
  linarith

theorem B1_eq (P : PairingData ok μ t A B C g) (gap : ∀ n, ok (n + 1) n ∧ ok n n) (y : ℝ) :
    B 1 y = t * y := by
  obtain ⟨a, b, hB⟩ := P.deg1
  have h0 := P.swap 1 0 (by norm_num)
  have h1 := P.swap 1 1 (by norm_num)
  have hC := P.C_step gap 0 (-1)
  simp only [P.mu0, P.mu1, P.B0, P.C0, hB, zero_add] at h0 h1 hC
  rw [hB, show a = 0 by linarith, show b = t by linarith]; ring

theorem C2_eq (P : PairingData ok μ t A B C g) (gap : ∀ n, ok (n + 1) n ∧ ok n n) (y : ℝ) :
    C 2 y = -t + (μ 2 - 1) * (t * y) := by
  have h1 := P.C_step gap 0 y
  have h2 := P.C_step gap 1 y
  simp only [P.mu0, P.mu1, P.B0, P.C0, P.B1_eq gap, zero_add] at h1 h2
  norm_num at h2
  rw [h2, h1]; ring

theorem B2_eq (P : PairingData ok μ t A B C g) (gap : ∀ n, ok (n + 1) n ∧ ok n n) (x : ℝ) :
    μ 2 * B 2 (-x) = -t * x * (1 + (μ 2 - 1) * x) := by
  obtain ⟨a, b, c, hB⟩ := P.deg2
  have h12 : μ 1 < μ 2 := P.mono (by norm_num)
  rw [P.mu1] at h12
  have h0 := P.swap 2 0 (by norm_num)
  have h1 := P.swap 2 1 (by norm_num)
  have h2 := P.swap 2 2 (by norm_num)
  have hC := P.C_step gap 0 (-μ 2)
  rw [P.C2_eq gap] at h2
  simp only [P.mu0, P.mu1, P.B0, P.C0, hB, zero_add] at h0 h1 h2 hC
  have ha : a = 0 := by linarith
  subst ha
  have hb : b = t + c := by linarith
  subst hb
  have hc : (μ 2 - 1) * (μ 2 * c + t * (μ 2 - 1)) = 0 := by linear_combination h2
  have hc' : μ 2 * c + t * (μ 2 - 1) = 0 :=
    (mul_eq_zero.mp hc).resolve_left (by linarith)
  rw [hB]
  linear_combination (x ^ 2 - x) * hc'

/-- The whole spectrum, for any rule that allows (1,n;n+1) and (1,n;n), such as the index rule: each mass follows from the one before, `μ (n+1) = 1 + q μ n`. -/
theorem mass_step (P : PairingData ok μ t A B C g) (gap : ∀ n, ok (n + 1) n ∧ ok n n) (ht : t ≠ 0)
    (n : ℕ) : μ (n + 1) = 1 + (μ 2 - 1) * μ n := by
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp [P.mu0, P.mu1]
  have h12 : μ 1 < μ 2 := P.mono (by norm_num)
  rw [P.mu1] at h12
  have hs := P.C_step gap n (-μ 2)
  rw [← P.swap 2 (n + 1) (by omega), ← P.swap 2 n (by omega), P.swap n 2 (by omega),
    P.C2_eq gap] at hs
  have e1 := P.B2_eq gap (μ (n + 1))
  have e2 := P.B2_eq gap (μ n)
  have hlt : μ n < μ (n + 1) := P.mono (Nat.lt_succ_self n)
  have key : t * (μ 2 - 1) * (μ (n + 1) - μ n) * (μ (n + 1) - (1 + (μ 2 - 1) * μ n)) = 0 := by
    linear_combination (-μ 2) * hs + e1 - e2
  have hne : t * (μ 2 - 1) * (μ (n + 1) - μ n) ≠ 0 :=
    mul_ne_zero (mul_ne_zero ht (by linarith)) (by linarith)
  linarith [(mul_eq_zero.mp key).resolve_left hne]

theorem coon (P : PairingData ok μ t A B C g) (gap : ∀ n, ok (n + 1) n ∧ ok n n) (ht : t ≠ 0)
    (n : ℕ) : μ n = ∑ k ∈ Finset.range n, (μ 2 - 1) ^ k := by
  induction n with
  | zero => simp [P.mu0]
  | succ n ih => rw [P.mass_step gap ht, geom_sum_succ, ← ih]; ring

/-- A collision two levels down is never allowed. -/
theorem no_double (P : PairingData ok μ t A B C g) (sign : ∀ h d, μ h ≤ 1 + μ d → ok h d)
    (small : ∀ n, μ (n + 1) ≤ 1 + μ n) (ht : t ≠ 0)
    (n : ℕ) : 1 + μ n < μ (n + 2) := by
  have gap : ∀ n, ok (n + 1) n ∧ ok n n := fun n => ⟨sign _ _ (small n), sign _ _ (by linarith)⟩
  by_contra hc
  push Not at hc
  have h12 : μ 1 < μ 2 := P.mono (by norm_num)
  rw [P.mu1] at h12
  have l1 : μ n < μ (n + 1) := P.mono (Nat.lt_succ_self n)
  have l2 : μ (n + 1) < μ (n + 2) := P.mono (Nat.lt_succ_self _)
  have a1 := P.e0 (n + 2) n (-μ 2) (by omega) (sign _ _ hc)
  have a2 := P.e0 (n + 2) (n + 1) (-μ 2) (by omega) (gap _).1
  have a3 := P.e0 (n + 1) n (-μ 2) (by omega) (gap _).1
  have a4 := P.e0 (n + 1) (n + 1) (-μ 2) le_rfl (gap _).2
  have hB : (μ (n + 1) - μ n) * (B (n + 2) (-μ 2) - B (n + 1) (-μ 2)) = 0 := by
    linear_combination a1 - a2 - a3 + a4
  have hB' := (mul_eq_zero.mp hB).resolve_left (by linarith)
  rw [P.swap _ 2 (by omega), P.swap _ 2 (by omega), P.C2_eq gap, P.C2_eq gap] at hB'
  have : t * (μ 2 - 1) * (μ (n + 2) - μ (n + 1)) = 0 := by linear_combination -hB'
  exact mul_ne_zero (mul_ne_zero ht (by linarith)) (by linarith) this

/-- Pairing at `c ≤ 0`, with no gap larger than the first, forces evenly spaced masses. -/
theorem evenly_spaced (P : PairingData ok μ t A B C g) (sign : ∀ h d, μ h ≤ 1 + μ d → ok h d)
    (small : ∀ n, μ (n + 1) ≤ 1 + μ n) (ht : t ≠ 0)
    (n : ℕ) : μ n = n := by
  have h12 : μ 1 < μ 2 := P.mono (by norm_num)
  have gap : ∀ n, ok (n + 1) n ∧ ok n n := fun n => ⟨sign _ _ (small n), sign _ _ (by linarith)⟩
  have h2 := small 1
  norm_num [P.mu1] at h12 h2
  have hq : μ 2 - 1 = 1 := by
    by_contra hne
    have hlt : μ 2 - 1 < 1 := lt_of_le_of_ne (by linarith) hne
    obtain ⟨N, hN⟩ := exists_pow_lt_of_lt_one (show (0 : ℝ) < 1 / 2 by norm_num) hlt
    have hd := P.no_double sign small ht N
    rw [P.coon gap ht N, P.coon gap ht (N + 2), Finset.sum_range_succ, Finset.sum_range_succ] at hd
    have hp : (μ 2 - 1) ^ (N + 1) ≤ (μ 2 - 1) ^ N :=
      pow_le_pow_of_le_one (by linarith) hlt.le (Nat.le_succ N)
    linarith
  rw [P.coon gap ht n, hq]; simp

end PairingData

/-- Six-point step: the paired residue is a product only for `t = 0` or `t = 1`. -/
theorem product_dichotomy (t : ℝ)
    (h : ∀ x y : ℝ, (1 - t * x) * (1 - t * y) = (1 - t) + t * ((1 - x) * (1 - y))) :
    t = 0 ∨ t = 1 := by
  have := h 1 1
  have h' : t * (t - 1) = 0 := by linear_combination this
  rcases mul_eq_zero.mp h' with h | h
  · exact Or.inl h
  · exact Or.inr (by linarith)
