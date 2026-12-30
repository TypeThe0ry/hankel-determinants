import Mathlib
import ShallitOP9

namespace ShallitOP9

private def bit (m : ℕ) : Fin 2 := ⟨m % 2, Nat.mod_lt _ (by decide)⟩

/-- Append the low `L` binary digits of `m` to an automaton state. -/
private def hw : ℕ → ℕ → Fin 4 → Fin 4
  | 0, _, x => x
  | L + 1, m, x => σ (hw L (m / 2) x) (bit m)

private theorem letter_block (L m t : ℕ) (hm : m < 2 ^ L) (ht : 0 < t) :
    letter (2 ^ L * t + m) = hw L m (letter t) := by
  induction L generalizing m with
  | zero =>
    have : m = 0 := by simpa using hm
    simp [this, hw]
  | succ L ih =>
    have hq : m / 2 < 2 ^ L := by rw [pow_succ] at hm; omega
    have he : 2 ^ (L + 1) * t + m = 2 * (2 ^ L * t + m / 2) + (bit m : ℕ) := by
      rw [pow_succ, mul_right_comm, mul_comm _ 2]
      change 2 * (2 ^ L * t) + m = 2 * (2 ^ L * t + m / 2) + m % 2
      omega
    rw [he, letter_double _ _ (Or.inl (by positivity)), ih _ hq, hw]

private theorem sum_pairs (n k : ℕ) (hk : k = n * 2) (F : ℕ → ℤ) :
    (∑ t : Fin k, F t) = ∑ u : Fin n, (F (2 * u) + F (2 * u + 1)) := by
  subst k
  rw [← (finProdFinEquiv (m := n) (n := 2)).sum_comp, Fintype.sum_prod_type]
  simp [finProdFinEquiv, Fin.sum_univ_two, Nat.add_comm]

private theorem letter_pair (r u : ℕ) (b : Fin 2) :
    letter (2 ^ (r + 1) + (2 * u + b)) = σ (letter (2 ^ r + u)) b := by
  rw [show 2 ^ (r + 1) + (2 * u + b) = 2 * (2 ^ r + u) + b by
    rw [pow_succ]; omega]
  exact letter_double _ _ (Or.inl (by positivity))

private theorem block_sum_pair (r : ℕ) (F : ℕ → Fin 4 → ℤ) :
    (∑ t : Fin (2 ^ (r + 1)), F t (letter (2 ^ (r + 1) + t))) =
      ∑ u : Fin (2 ^ r),
        (F (2 * u) (σ (letter (2 ^ r + u)) 0) +
          F (2 * u + 1) (σ (letter (2 ^ r + u)) 1)) := by
  calc
    _ = ∑ u : Fin (2 ^ r),
          (F (2 * u) (letter (2 ^ (r + 1) + (2 * u))) +
            F (2 * u + 1) (letter (2 ^ (r + 1) + (2 * u + 1)))) := by
      exact sum_pairs (2 ^ r) _ (pow_succ 2 r) (fun t => F t (letter (2 ^ (r + 1) + t)))
    _ = _ := by
      apply Finset.sum_congr rfl
      intro u _
      have h0 := letter_pair r u 0
      have h1 := letter_pair r u 1
      simp only [Fin.val_zero, Fin.val_one, Nat.add_zero] at h0 h1
      rw [h0, h1]

private abbrev CountVec := ℤ × ℤ × ℤ × ℤ

private def evalWeight (v : CountVec) (w : Fin 4 → ℤ) : ℤ :=
  v.1 * w 0 + v.2.1 * w 1 + v.2.2.1 * w 2 + v.2.2.2 * w 3

/-- Push letter counts along one branch of the morphism. -/
private def push (b : Fin 2) : CountVec → CountVec
  | (n₀, n₁, n₂, n₃) =>
    if b = 0 then (n₀ + n₂, n₁, n₃, 0) else (0, n₀ + n₃, n₁, n₂)

private theorem eval_push (b : Fin 2) (v : CountVec) (w : Fin 4 → ℤ) :
    evalWeight (push b v) w = evalWeight v (fun x => w (σ x b)) := by
  obtain ⟨n₀, n₁, n₂, n₃⟩ := v
  fin_cases b <;> simp [evalWeight, push, σ] <;> ring

/-- The letter counts of the `r`-fold substituted word starting at letter `1 : Fin 4`. -/
private def counts : ℕ → CountVec
  | 0 => (0, 1, 0, 0)
  | r + 1 =>
    let (n₀, n₁, n₂, n₃) := counts r
    (n₀ + n₂, n₀ + n₁ + n₃, n₁ + n₃, n₂)

private theorem eval_counts_succ (r : ℕ) (w : Fin 4 → ℤ) :
    evalWeight (counts (r + 1)) w =
      evalWeight (counts r) (fun x => w (σ x 0) + w (σ x 1)) := by
  generalize h : counts r = v
  obtain ⟨n₀, n₁, n₂, n₃⟩ := v
  simp [counts, h, evalWeight, σ]
  ring

private theorem eval_counts (r : ℕ) (w : Fin 4 → ℤ) :
    (∑ t : Fin (2 ^ r), w (letter (2 ^ r + t))) = evalWeight (counts r) w := by
  induction r generalizing w with
  | zero =>
    have h : letter 1 = 1 := by decide
    change (∑ t : Fin 1, w (letter (1 + t))) = evalWeight (counts 0) w
    simp [h, evalWeight, counts]
  | succ r ih =>
    rw [block_sum_pair r (fun _ x => w x), eval_counts_succ]
    exact ih (fun x => w (σ x 0) + w (σ x 1))

/-- Signed counts after splitting the block at exponent `r + 1` by parity. -/
private def signedCounts (r : ℕ) : CountVec :=
  let (n₀, n₁, n₂, n₃) := counts r
  (n₀ + n₂, n₁ - (n₀ + n₃), n₃ - n₁, -n₂)

private theorem eval_signedCounts (r : ℕ) (w : Fin 4 → ℤ) :
    (∑ t : Fin (2 ^ (r + 1)), (-1 : ℤ) ^ (t : ℕ) * w (letter (2 ^ (r + 1) + t))) =
      evalWeight (signedCounts r) w := by
  rw [block_sum_pair r (fun t x => (-1 : ℤ) ^ t * w x)]
  simp only [pow_add, pow_mul, neg_one_sq, one_pow, pow_one, one_mul, mul_neg, mul_one,
    neg_one_mul, ← sub_eq_add_neg]
  rw [eval_counts r (fun x => w (σ x 0) - w (σ x 1))]
  generalize h : counts r = v
  obtain ⟨n₀, n₁, n₂, n₃⟩ := v
  simp [signedCounts, h, evalWeight, σ]
  ring

/-- From level three onward the count vector lies on the doubling eigenline. -/
private theorem counts_tail (k : ℕ) :
    counts (3 + k) = (2 * (2 : ℤ) ^ k, 3 * (2 : ℤ) ^ k, 2 * (2 : ℤ) ^ k, (2 : ℤ) ^ k) := by
  induction k with
  | zero => decide
  | succ k ih =>
    rw [Nat.add_succ, counts, ih, pow_succ]
    simp only [Prod.mk.injEq]
    constructor
    · ring
    constructor
    · ring
    constructor <;> ring

private def letterWeight (x : Fin 4) : ℤ := (x : ℕ) + 1

private def nextReach (S : Finset CountVec) : Finset CountVec :=
  S.image (push 0) ∪ S.image (push 1)

/-- All push-forwards by words of exactly `L` binary digits. -/
private def reachable (v : CountVec) : ℕ → Finset CountVec
  | 0 => {v}
  | L + 1 => nextReach (reachable v L)

private theorem reachable_weight (v z : CountVec) (L : ℕ) (hz : z ∈ reachable v L) :
    ∃ m < 2 ^ L, ∀ w : Fin 4 → ℤ,
      evalWeight z w = evalWeight v (fun x => w (hw L m x)) := by
  induction L generalizing z with
  | zero =>
    have : z = v := Finset.mem_singleton.mp hz
    subst z
    exact ⟨0, by decide, fun _ => rfl⟩
  | succ L ih =>
    simp only [reachable, nextReach, Finset.mem_union, Finset.mem_image] at hz
    obtain ⟨b, u, hu, rfl⟩ : ∃ (b : Fin 2) (u : CountVec), u ∈ reachable v L ∧ push b u = z := by
      rcases hz with ⟨u, hu, he⟩ | ⟨u, hu, he⟩
      · exact ⟨0, u, hu, he⟩
      · exact ⟨1, u, hu, he⟩
    obtain ⟨m, hm, he⟩ := ih u hu
    have hb := b.isLt
    have hdiv : (2 * m + (b : ℕ)) / 2 = m := by omega
    have hbit : bit (2 * m + (b : ℕ)) = b := by
      apply Fin.ext
      change (2 * m + (b : ℕ)) % 2 = b
      omega
    refine ⟨2 * m + (b : ℕ), ?_, fun w => ?_⟩
    · rw [pow_succ]; omega
    · rw [eval_push, he]
      simp only [hw, hdiv, hbit]

private def stableAt (v : CountVec) (k : ℕ) : Prop :=
  reachable v (k + 1) = reachable v k ∧
    ∀ L : Fin (k + 1), ∃ z ∈ reachable v L, evalWeight z letterWeight ≠ 0

private theorem stable_has_nonzero (v : CountVec) (k L : ℕ) (h : stableAt v k) :
    ∃ z ∈ reachable v L, evalWeight z letterWeight ≠ 0 := by
  obtain ⟨hfix, hsmall⟩ := h
  by_cases hL : L ≤ k
  · exact hsmall ⟨L, by omega⟩
  · obtain ⟨n, rfl⟩ := Nat.exists_eq_add_of_le (show k ≤ L by omega)
    have htail (n : ℕ) : reachable v (k + n) = reachable v k := by
      induction n with
      | zero => simp
      | succ n ih =>
        rw [Nat.add_succ, reachable, ih]
        exact hfix
    rw [htail]
    exact hsmall ⟨k, by omega⟩

-- Each certificate checks every level through the first displayed fixed point.
private theorem stable_signedCounts_zero : stableAt (signedCounts 0) 5 := by
  unfold stableAt
  decide

private theorem stable_signedCounts_one : stableAt (signedCounts 1) 5 := by
  unfold stableAt
  decide

private theorem stable_signedCounts_two : stableAt (signedCounts 2) 9 := by
  unfold stableAt
  decide

private theorem stable_signedCounts_three : stableAt (signedCounts 3) 4 := by
  unfold stableAt
  decide

private theorem signed_tail_eval (k : ℕ) (w : Fin 4 → ℤ) :
    evalWeight (signedCounts (3 + k)) w = (2 : ℤ) ^ k * evalWeight (signedCounts 3) w := by
  unfold signedCounts
  rw [counts_tail, show counts 3 = (2, 3, 2, 1) by decide]
  simp only [evalWeight]
  ring

private theorem exists_nonzero_weight (r L : ℕ) :
    ∃ m < 2 ^ L, evalWeight (signedCounts r) (fun x => letterWeight (hw L m x)) ≠ 0 := by
  have pick (r k : ℕ) (h : stableAt (signedCounts r) k) :
      ∃ m < 2 ^ L, evalWeight (signedCounts r) (fun x => letterWeight (hw L m x)) ≠ 0 := by
    obtain ⟨z, hz, hn⟩ := stable_has_nonzero (signedCounts r) k L h
    obtain ⟨m, hm, he⟩ := reachable_weight (signedCounts r) z L hz
    exact ⟨m, hm, he letterWeight ▸ hn⟩
  by_cases hr : 3 ≤ r
  · obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le hr
    obtain ⟨m, hm, hn⟩ := pick 3 4 stable_signedCounts_three
    exact ⟨m, hm, by rw [signed_tail_eval]; exact mul_ne_zero (by positivity) hn⟩
  · interval_cases r
    · exact pick 0 5 stable_signedCounts_zero
    · exact pick 1 5 stable_signedCounts_one
    · exact pick 2 9 stable_signedCounts_two

/-- T3 (main). For `L < j` some residue `m < 2^L` has nonzero alternating sum over the
progression `2^j + m + 2^L t`, `t < 2^(j-L)`. This is the d_m criterion of `pow2_family_proof.md`
(steps 4-6): push-forward vectors under the letter maps f,g, `N_r = 2^(r-3) N_3`, and stabilisation
of the finite set `S_L`. -/
theorem pow2_dm_ne_zero (j L : ℕ) (hL : L < j) :
    ∃ m < 2 ^ L, ∑ t : Fin (2 ^ (j - L)), (-1 : ℤ) ^ (t : ℕ) * a (2 ^ j + m + 2 ^ L * t) ≠ 0 := by
  obtain ⟨r, hr⟩ : ∃ r : ℕ, j - L = r + 1 := ⟨j - L - 1, by omega⟩
  have hj : j = L + (r + 1) := by omega
  rw [hr, hj]
  obtain ⟨m, hm, hn⟩ := exists_nonzero_weight r L
  refine ⟨m, hm, ?_⟩
  let w : Fin 4 → ℤ := fun x => letterWeight (hw L m x)
  have hsum :
      (∑ t : Fin (2 ^ (r + 1)), (-1 : ℤ) ^ (t : ℕ) * a (2 ^ (L + (r + 1)) + m + 2 ^ L * t)) =
        ∑ t : Fin (2 ^ (r + 1)), (-1 : ℤ) ^ (t : ℕ) * w (letter (2 ^ (r + 1) + t)) := by
    apply Finset.sum_congr rfl
    intro t _
    have hindex : 2 ^ (L + (r + 1)) + m + 2 ^ L * (t : ℕ) =
        2 ^ L * (2 ^ (r + 1) + t) + m := by
      rw [pow_add]
      ring
    rw [hindex, a, letter_block L m _ hm (by positivity)]
    rfl
  rw [hsum, eval_signedCounts]
  exact hn

end ShallitOP9
