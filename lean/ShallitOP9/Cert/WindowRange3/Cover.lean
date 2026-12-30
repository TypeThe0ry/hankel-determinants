import ShallitOP9.Window

namespace ShallitOP9.WindowRange3

private def checkWindow : ℕ → ℕ → ℕ → Bool
  | 0, _, _ => true
  | m + 1, k, j =>
    (letter k).val == (letter j).val && checkWindow m (k + 1) (j + 1)

private theorem checkWindow_sound {m k j : ℕ} (h : checkWindow m k j = true) :
    ∀ i < m, a (k + i) = a (j + i) := by
  induction m generalizing k j with
  | zero => omega
  | succ m ih =>
    simp only [checkWindow, Bool.and_eq_true, beq_iff_eq] at h
    intro i hi
    cases i with
    | zero => simpa [a] using congrArg (fun t : ℕ => (t : ℤ) + 1) h.1
    | succ i =>
      simpa only [Nat.add_succ, Nat.succ_add] using ih h.2 i (by omega)

/-- Bit `j` records that `j` has a determinant witness. -/
def shiftMask : List ℕ → ℕ
  | [] => 0
  | j :: js => (Nat.shiftLeft 1 j) ||| shiftMask js

private theorem mem_of_testBit {js : List ℕ} {j : ℕ}
    (h : (shiftMask js).testBit j = true) : j ∈ js := by
  induction js with
  | nil => simp [shiftMask] at h
  | cons a js ih =>
    simp only [shiftMask, Nat.shiftLeft_eq', Nat.shiftLeft_eq, one_mul, Nat.testBit_or,
      Nat.testBit_two_pow, Bool.or_eq_true,
      decide_eq_true_eq] at h
    exact List.mem_cons.mpr (h.elim (fun he => Or.inl he.symm) (fun ht => Or.inr (ih ht)))

private def checkAllowed (mask : ℕ) : ℕ → ℕ → Bool
  | 0, _ => true
  | count + 1, j => mask.testBit j && checkAllowed mask count (j + 1)

private theorem checkAllowed_sound {mask count j : ℕ}
    (h : checkAllowed mask count j = true) (d : ℕ) (hd : d < count) :
    mask.testBit (j + d) = true := by
  induction count generalizing j d with
  | zero => omega
  | succ count ih =>
    simp only [checkAllowed, Bool.and_eq_true] at h
    cases d with
    | zero => simpa using h.1
    | succ d => simpa only [Nat.add_succ, Nat.succ_add] using ih h.2 d (by omega)

/-- A run maps `count` starting positions to consecutive representatives from `j`.
One window comparison certifies the whole run, including the final window's tail. -/
def checkCover (n mask : ℕ) : ℕ → List (ℕ × ℕ) → Bool
  | _, [] => true
  | k, (j, count) :: rest => checkAllowed mask count j &&
      (k == j || checkWindow (2 * n - 1 + (count - 1)) k j) &&
      checkCover n mask (k + count) rest

/-- Number of starting positions represented by the runs. -/
def coverWidth : List (ℕ × ℕ) → ℕ
  | [] => 0
  | (_, count) :: rest => count + coverWidth rest

theorem coverSound (n lo hi mask : ℕ) (reps : List (ℕ × ℕ))
    (hlen : lo + coverWidth reps = hi) (h : checkCover n mask lo reps = true) :
    ∀ k, lo ≤ k → k < hi →
      ∃ j, mask.testBit j = true ∧ hankel n k = hankel n j := by
  subst hi
  induction reps generalizing lo with
  | nil => simp only [coverWidth, Nat.add_zero]; omega
  | cons pair reps ih =>
    obtain ⟨j, count⟩ := pair
    simp only [checkCover, Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at h
    intro k hlo hhi
    simp only [coverWidth] at hhi
    by_cases hk : k < lo + count
    · let d := k - lo
      have hd : d < count := by dsimp [d]; omega
      have he : k = lo + d := by dsimp [d]; omega
      refine ⟨j + d, checkAllowed_sound h.1.1 d hd, ?_⟩
      rcases h.1.2 with rfl | hw
      · rw [he]
      · apply hankel_eq_of_window
        intro i hi
        rw [he, Nat.add_assoc, Nat.add_assoc]
        exact checkWindow_sound hw (d + i) (by omega)
    · exact ih (lo + count) h.2 k (by omega) (by omega)

/-- Combine a checked run block with the representative witnesses for its order. -/
theorem coverDet (n lo hi : ℕ) (js : List ℕ) (mask : ℕ) (runs : List (ℕ × ℕ))
    (hm : shiftMask js = mask) (hc : ∀ j ∈ js, (hankel n j).det ≠ 0)
    (hlen : lo + coverWidth runs = hi) (h : checkCover n mask lo runs = true)
    (k : ℕ) (hl : lo ≤ k) (hh : k < hi) : (hankel n k).det ≠ 0 := by
  obtain ⟨j, hj, he⟩ := coverSound n lo hi mask runs hlen h k hl hh
  rw [← hm] at hj
  rw [he]
  exact hc j (mem_of_testBit hj)

end ShallitOP9.WindowRange3
