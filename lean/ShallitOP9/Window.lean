import ShallitOP9.Cert.Range
import ShallitOP9.Cert.WindowRange

namespace ShallitOP9

/-- Two length-`m` windows of the automatic word agree at every offset. -/
abbrev LetterWindowEq (m k k' : ℕ) : Prop :=
  ∀ i : Fin m, letter (k + i) = letter (k' + i)

private theorem letter_split (k : ℕ) :
    letter k = σ (letter (k / 2)) ⟨k % 2, by omega⟩ := by
  by_cases h : k = 0
  · subst k
    decide
  · have hparity : 0 < k / 2 ∨ (⟨k % 2, by omega⟩ : Fin 2) = 1 := by
      by_cases hq : 0 < k / 2
      · exact Or.inl hq
      · exact Or.inr (Fin.ext (by change k % 2 = 1; omega))
    have hdouble := letter_double (k / 2) ⟨k % 2, by omega⟩ hparity
    change letter (2 * (k / 2) + k % 2) = _ at hdouble
    simpa only [show 2 * (k / 2) + k % 2 = k by omega] using hdouble

/-- With the same starting parity, every index in the image window is determined
by its parent offset and parity. The greatest possible parent offset is `m / 2`. -/
private theorem window_double {m l k k' : ℕ} (hlen : m / 2 + 1 ≤ l)
    (h : LetterWindowEq l k k') (b : Fin 2) :
    LetterWindowEq m (2 * k + b) (2 * k' + b) := by
  intro i
  have hb := b.isLt
  have hi := i.isLt
  let j : Fin l := ⟨((b : ℕ) + i) / 2, by omega⟩
  have hleft : (2 * k + (b : ℕ) + i) / 2 = k + j := by
    dsimp [j]
    omega
  have hright : (2 * k' + (b : ℕ) + i) / 2 = k' + j := by
    dsimp [j]
    omega
  rw [letter_split (2 * k + (b : ℕ) + i), letter_split (2 * k' + (b : ℕ) + i),
    hleft, hright, h j]
  congr 1
  apply Fin.ext
  change (2 * k + (b : ℕ) + i) % 2 = (2 * k' + (b : ℕ) + i) % 2
  omega

private def smallWindowBound : ℕ → ℕ
  | 1 => 8
  | 2 => 24
  | 3 => 48
  | _ => 1

set_option maxHeartbeats 0 in
/-- The prefix representatives for lengths 1, 2, and 3 are closed under
both starting parities of the substitution. -/
private theorem smallWindow_closed (m : ℕ) (hm : 1 ≤ m) (hm' : m ≤ 3) :
    ∀ (k : Fin (smallWindowBound m)) (b : Fin 2),
      ∃ k' : Fin (smallWindowBound m), LetterWindowEq m (2 * (k : ℕ) + b) k' := by
  interval_cases m <;> decide +kernel

private theorem smallWindow_cover (m : ℕ) (hm : 1 ≤ m) (hm' : m ≤ 3) (k : ℕ) :
    ∃ k' : Fin (smallWindowBound m), LetterWindowEq m k k' := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    by_cases hk : k = 0
    · subst k
      have hpos : 0 < smallWindowBound m := by
        interval_cases m <;> decide
      exact ⟨⟨0, hpos⟩, fun _ => rfl⟩
    · let b : Fin 2 := ⟨k % 2, by omega⟩
      obtain ⟨j, hj⟩ := ih (k / 2) (by omega)
      obtain ⟨r, hr⟩ := smallWindow_closed m hm hm' j b
      have he : 2 * (k / 2) + (b : ℕ) = k := by
        dsimp [b]
        omega
      have hd := window_double (m := m) (by omega) hj b
      rw [he] at hd
      exact ⟨r, fun i => (hd i).trans (hr i)⟩

/-- An exclusive prefix bound for representatives of all length-`m` windows. -/
def windowBound (m : ℕ) : ℕ :=
  if h : m ≤ 3 then smallWindowBound m else 2 * windowBound (m / 2 + 1)
termination_by m
decreasing_by omega

/-- Every positive-length window has a representative starting below `windowBound m`. -/
theorem letter_window_cover (m : ℕ) (hm : 1 ≤ m) (k : ℕ) :
    ∃ k' < windowBound m, LetterWindowEq m k k' := by
  induction m using Nat.strong_induction_on generalizing k with
  | _ m ih =>
    rw [windowBound]
    split
    next h =>
      obtain ⟨j, hj⟩ := smallWindow_cover m hm h k
      exact ⟨j, j.isLt, hj⟩
    next h =>
      obtain ⟨j, hj, hw⟩ := ih (m / 2 + 1) (by omega) (by omega) (k / 2)
      let b : Fin 2 := ⟨k % 2, by omega⟩
      have he : 2 * (k / 2) + (b : ℕ) = k := by
        dsimp [b]
        omega
      have hd := window_double (m := m) (Nat.le_refl _) hw b
      rw [he] at hd
      exact ⟨2 * j + (b : ℕ), by have := b.isLt; omega, hd⟩

/-- Integer-valued windows have the same prefix cover as letter windows. -/
theorem window_cover (m : ℕ) (hm : 1 ≤ m) (k : ℕ) :
    ∃ k' < windowBound m, ∀ i < m, a (k + i) = a (k' + i) := by
  obtain ⟨j, hj, hw⟩ := letter_window_cover m hm k
  refine ⟨j, hj, fun i hi => ?_⟩
  unfold a
  rw [show letter (k + i) = letter (j + i) from hw ⟨i, hi⟩]

/-- An order-`n` Hankel matrix uses only the length-`2*n-1` window. -/
theorem hankel_eq_of_window {n k k' : ℕ}
    (h : ∀ i < 2 * n - 1, a (k + i) = a (k' + i)) : hankel n k = hankel n k' := by
  ext i j
  have hi := i.isLt
  have hj := j.isLt
  simpa only [hankel, Matrix.of_apply, Nat.add_assoc] using
    h ((i : ℕ) + j) (by omega)

private theorem windowBound_le_at_order :
    ∀ n : Fin 9, windowBound (2 * (n : ℕ) - 1) ≤
      (if (n : ℕ) ≤ 5 then 192 else 384) := by
  decide +kernel

/-- Every Hankel determinant of order at most eight is nonzero at every shift. -/
theorem hankel_det_ne_zero_all_k_le8 (n : ℕ) (hn : n ≤ 8) (k : ℕ) :
    (hankel n k).det ≠ 0 := by
  by_cases hzero : n = 0
  · subst n
    rw [Matrix.det_fin_zero]
    exact one_ne_zero
  obtain ⟨j, hj, hwindow⟩ := window_cover (2 * n - 1) (by omega) k
  rw [hankel_eq_of_window hwindow]
  by_cases hcert : j ≤ 200
  · exact hankel_det_ne_zero_range n j (by omega) hcert
  have hb := windowBound_le_at_order ⟨n, by omega⟩
  change windowBound (2 * n - 1) ≤ (if n ≤ 5 then 192 else 384) at hb
  split at hb
  next => omega
  next hlarge =>
    have hn' : 6 ≤ n := by omega
    have hlo : 201 ≤ j := by omega
    have hhi : j < 384 := lt_of_lt_of_le hj hb
    interval_cases n
    · exact window_row_6 j hlo hhi
    · exact window_row_7 j hlo hhi
    · exact window_row_8 j hlo hhi

end ShallitOP9
