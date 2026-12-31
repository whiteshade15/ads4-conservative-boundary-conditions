import Mathlib

/-! Algebraic core of section 4a of PROOF.md.
`r n`, `r' n` stand for R_{w+n,l}(b), R'_{w+n,l}(b); the hypotheses are (2.3).
NOT formalised: the field equations, the boost action (2.1), sections 1-3, 4b-4d. -/

open Filter Topology

namespace AdsBoundary

/-- Boundary data of the radial functions at the frequencies w, w+1, w+2, ... -/
structure Ladder (l w : ℝ) (r r' : ℕ → ℝ) : Prop where
  up : ∀ n, r' n = (w + n + l + 1) * r (n + 1)
  down : ∀ n, r' (n + 1) = (l - w - n) * r n
  nz : ∀ n, r n ≠ 0 ∨ r' n ≠ 0

variable {l w : ℝ} {r r' : ℕ → ℝ}

theorem Ladder.prod (h : Ladder l w r r') (n : ℕ) :
    r' n * r' (n + 1) = (l * (l + 1) - (w + n) * (w + n + 1)) * (r n * r (n + 1)) := by
  rw [h.up n, h.down n]; ring

/-- dim E = 0 is impossible: R cannot vanish at all the frequencies. -/
theorem dim_zero (h : Ladder l w r r') : ¬ ∀ n, r n = 0 := by
  intro h0
  have := h.up 0
  rcases h.nz 0 with h1 | h1
  · exact h1 (h0 0)
  · apply h1; rw [this, h0]; simp

/-- dim E = 1: if r' = mu r whenever r ≠ 0, then mu = 0. -/
theorem dim_one (h : Ladder l w r r') (hl : 0 < l) (hw : 0 < w) (mu : ℝ)
    (hm : ∀ n, r n ≠ 0 → r' n = mu * r n) : mu = 0 := by
  obtain ⟨n, hn⟩ := exists_nat_gt l
  have hneg : l * (l + 1) - (w + n) * (w + n + 1) < 0 := by nlinarith
  by_cases h0 : r n = 0
  · have h1 : r (n + 1) ≠ 0 := by
      intro h1
      rcases h.nz n with h2 | h2
      · exact h2 h0
      · apply h2; rw [h.up n, h1]; ring
    have h2 := hm _ h1
    rw [h.down n, h0, mul_zero] at h2
    rcases mul_eq_zero.mp h2.symm with h3 | h3
    · exact h3
    · exact absurd h3 h1
  · by_cases h1 : r (n + 1) = 0
    · have h2 := hm _ h0
      rw [h.up n, h1, mul_zero] at h2
      rcases mul_eq_zero.mp h2.symm with h3 | h3
      · exact h3
      · exact absurd h3 h0
    · have hp := h.prod n
      rw [hm _ h0, hm _ h1] at hp
      have hne : r n * r (n + 1) ≠ 0 := mul_ne_zero h0 h1
      have : mu * mu = l * (l + 1) - (w + n) * (w + n + 1) := by
        apply mul_right_cancel₀ hne; linarith [hp]
      nlinarith [mul_self_nonneg mu]

open Polynomial in
/-- A real quartic vanishing at (w+n)(w+n+1) for every n has zero coefficients. -/
theorem quartic_zero (hw : 0 < w) (c0 c1 c2 c3 c4 : ℝ)
    (h : ∀ n : ℕ, c4 * ((w + n) * (w + n + 1)) ^ 4 + c3 * ((w + n) * (w + n + 1)) ^ 3
      + c2 * ((w + n) * (w + n + 1)) ^ 2 + c1 * ((w + n) * (w + n + 1)) + c0 = 0) :
    c4 = 0 ∧ c3 = 0 ∧ c2 = 0 ∧ c1 = 0 ∧ c0 = 0 := by
  set p : ℝ[X] := C c4 * X ^ 4 + C c3 * X ^ 3 + C c2 * X ^ 2 + C c1 * X + C c0 with hp
  have hinj : Function.Injective (fun n : ℕ => (w + n) * (w + n + 1)) := by
    apply StrictMono.injective
    apply strictMono_nat_of_lt_succ
    intro n
    have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    push_cast
    nlinarith
  have hz : p = 0 := by
    apply Polynomial.eq_zero_of_infinite_isRoot
    apply (Set.infinite_range_of_injective hinj).mono
    rintro _ ⟨n, rfl⟩
    have := h n
    simp only [Set.mem_ofPred_eq, Polynomial.IsRoot, hp, eval_add, eval_mul, eval_C, eval_pow, eval_X]
    exact this
  have hc : ∀ k, p.coeff k = 0 := by intro k; rw [hz]; simp
  have e0 := hc 0
  have e1 := hc 1
  have e2 := hc 2
  have e3 := hc 3
  have e4 := hc 4
  simp [hp, coeff_X, coeff_C, coeff_X_pow] at e0 e1 e2 e3 e4
  exact ⟨e4, e3, e2, e1, e0⟩

/-- dim E = 2 is impossible: `(m+t1)(m+t2) = a (w+n)^2` for m = r'/r at every n.
Here t = (t1+t2)/2, d = ((t1-t2)/2)^2 and a = sigma^2. -/
theorem dim_two (h : Ladder l w r r') (hl : 0 < l) (hw : 0 < w) (t1 t2 a : ℝ)
    (hr : ∀ n, r n ≠ 0)
    (hm : ∀ n, (r' n + t1 * r n) * (r' n + t2 * r n) = a * (w + n) ^ 2 * r n ^ 2) : False := by
  set t := (t1 + t2) / 2 with ht
  set d := ((t1 - t2) / 2) ^ 2 with hd
  set L := l * (l + 1) with hL
  have hLpos : 0 < L := by positivity
  have hd0 : 0 ≤ d := sq_nonneg _
  let u : ℕ → ℝ := fun n => r' n / r n + t
  have hu : ∀ n, u n ^ 2 = a * (w + n) ^ 2 + d := by
    intro n
    have h1 := hm n
    have h0 := hr n
    have : (r' n / r n + t1) * (r' n / r n + t2) = a * (w + n) ^ 2 := by
      field_simp
      linarith [h1]
    simp only [u, ht, hd]
    linear_combination this
  have huv : ∀ n : ℕ, (u n - t) * (u (n + 1) - t) = L - (w + n) * (w + n + 1) := by
    intro n
    have h1 := h.prod n
    have h0 := hr n
    have h2 := hr (n + 1)
    simp only [u, add_sub_cancel_right]
    rw [div_mul_div_comm, h1, hL]
    field_simp
  -- elimination of the signs
  have key : ∀ n : ℕ, ∀ X, X = (w + n) * (w + n + 1) →
      (t ^ 2 * (a * (2 * X + 1) + 2 * d) - (a ^ 2 * X ^ 2 + a * d * (2 * X + 1) + d ^ 2)
        - (t ^ 2 + X - L) ^ 2) ^ 2
      - 4 * (X - L) ^ 2 * (a ^ 2 * X ^ 2 + a * d * (2 * X + 1) + d ^ 2) = 0 := by
    intro n X hX
    have h1 := hu n
    have h2 := hu (n + 1)
    push_cast at h2
    have h3 := huv n
    rw [← hX] at h3
    have hs : u n ^ 2 + u (n + 1) ^ 2 = a * (2 * X + 1) + 2 * d := by rw [h1, h2, hX]; ring
    have hp : u n ^ 2 * u (n + 1) ^ 2 = a ^ 2 * X ^ 2 + a * d * (2 * X + 1) + d ^ 2 := by
      rw [h1, h2, hX]; ring
    rw [← hs, ← hp]
    have h4 : t ^ 2 * (u n ^ 2 + u (n + 1) ^ 2) - u n ^ 2 * u (n + 1) ^ 2 - (t ^ 2 + X - L) ^ 2
        = 2 * (X - L) * (u n * u (n + 1)) := by
      have h5 : t * (u n + u (n + 1)) = u n * u (n + 1) + t ^ 2 + X - L := by linear_combination -h3
      have h6 := congrArg (· ^ 2) h5
      linear_combination h6
    rw [h4]; ring
  have co := quartic_zero hw
    ((t ^ 2 * (a + 2 * d) - a * d - d ^ 2 - (t ^ 2 - L) ^ 2) ^ 2 - 4 * L ^ 2 * (a * d + d ^ 2))
    (2 * (2 * a * t ^ 2 - 2 * a * d - 2 * (t ^ 2 - L)) * (t ^ 2 * (a + 2 * d) - a * d - d ^ 2 - (t ^ 2 - L) ^ 2)
      - 4 * (2 * a * d * L ^ 2 - 2 * L * (a * d + d ^ 2)))
    ((2 * a * t ^ 2 - 2 * a * d - 2 * (t ^ 2 - L)) ^ 2
      - 2 * (a ^ 2 + 1) * (t ^ 2 * (a + 2 * d) - a * d - d ^ 2 - (t ^ 2 - L) ^ 2)
      - 4 * (a ^ 2 * L ^ 2 - 4 * a * d * L + a * d + d ^ 2))
    (-2 * (a ^ 2 + 1) * (2 * a * t ^ 2 - 2 * a * d - 2 * (t ^ 2 - L)) - 4 * (2 * a * d - 2 * L * a ^ 2))
    ((a ^ 2 + 1) ^ 2 - 4 * a ^ 2)
    (by intro n; have := key n _ rfl; linear_combination this)
  obtain ⟨c4, _, c2, c1, _⟩ := co
  have ha0 : 0 ≤ a := by
    by_contra hneg
    push Not at hneg
    obtain ⟨n, hn⟩ := exists_nat_gt (d / (-a))
    have h1 := hu (n + 1)
    push_cast at h1
    have h2 : d < n * (-a) := (div_lt_iff₀ (by linarith)).mp hn
    have hn0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    have h3 : (n : ℝ) ≤ (w + (n + 1)) ^ 2 := by nlinarith
    nlinarith [sq_nonneg (u (n + 1)), mul_le_mul_of_nonneg_left h3 (by linarith : 0 ≤ -a)]
  have ha : a = 1 := by
    have : (a ^ 2 - 1) ^ 2 = 0 := by linear_combination c4
    have h2 : a ^ 2 - 1 = 0 := by simpa using this
    nlinarith
  subst ha
  have hdz : d * (L + d) = 0 := by
    have e : d * (L + d) = 0 := by
      linear_combination (1 / 4 : ℝ) * c1 + (1 / 4 : ℝ) * (L - d) * c2
    exact e
  have hd1 : d = 0 := by
    rcases mul_eq_zero.mp hdz with h1 | h1
    · exact h1
    · linarith
  clear key c4 c2 c1 hdz ha0 hm
  clear_value u t d L
  -- now u n = ± (w+n) ; two consecutive products
  have hpm : ∀ n : ℕ, u n = w + n ∨ u n = -(w + n) := by
    intro n
    have := hu n
    rw [hd1] at this
    exact sq_eq_sq_iff_eq_or_eq_neg.mp (by linarith)
  have step : ∀ n : ℕ, (n : ℝ) > L + t ^ 2 + |t| + 1 →
      (u n = w + n ∧ u (n + 1) = -(w + n + 1) ∧ t + t ^ 2 = L) ∨
      (u n = -(w + n) ∧ u (n + 1) = w + n + 1 ∧ -t + t ^ 2 = L) := by
    intro n hn
    have h1 := huv n
    have habs := abs_nonneg t
    have ht1 := le_abs_self t
    have ht2 := neg_abs_le t
    have hq := hpm (n + 1)
    push_cast at hq
    have hsq := sq_nonneg t
    have hN : (1 : ℝ) < n := by linarith
    have hNt : |t| < n := by linarith
    have hNL : L < n := by linarith
    have hX : L < (w + n) * (w + n + 1) := by nlinarith
    rcases hpm n with h2 | h2 <;> rcases hq with h3 | h3
    · exfalso
      rw [h2, h3] at h1
      have p1 : 0 < w + n - t := by linarith
      have p2 : 0 < w + (n + 1) - t := by linarith
      have := mul_pos p1 p2
      linarith
    · left
      refine ⟨h2, by linarith, ?_⟩
      rw [h2, h3] at h1
      linear_combination h1
    · right
      refine ⟨h2, by linarith, ?_⟩
      rw [h2, h3] at h1
      linear_combination h1
    · exfalso
      rw [h2, h3] at h1
      have p1 : 0 < w + n + t := by linarith
      have p2 : 0 < w + (n + 1) + t := by linarith
      have := mul_pos p1 p2
      have e : (-(w + n) - t) * (-(w + (n + 1)) - t) = (w + n + t) * (w + (n + 1) + t) := by ring
      rw [e] at h1
      linarith
  obtain ⟨n, hn⟩ := exists_nat_gt (L + t ^ 2 + |t| + 1)
  have hn' : ((n + 1 : ℕ) : ℝ) > L + t ^ 2 + |t| + 1 := by push_cast; linarith
  have hn0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have s1 := step n hn
  have s2 := step (n + 1) hn'
  push_cast at s2
  have ht0 : t + t ^ 2 = L ∧ -t + t ^ 2 = L := by
    rcases s1 with ⟨_, b, c⟩ | ⟨_, b, c⟩ <;> rcases s2 with ⟨b', _, c'⟩ | ⟨b', _, c'⟩
    · exfalso; linarith
    · exact ⟨c, c'⟩
    · exact ⟨c', c⟩
    · exfalso; linarith
  have : t = 0 := by linarith [ht0.1, ht0.2]
  rw [this] at ht0
  linarith [ht0.1]

end AdsBoundary

#print axioms AdsBoundary.dim_zero
#print axioms AdsBoundary.dim_one
#print axioms AdsBoundary.dim_two
