import ShallitOP9.Window

namespace ShallitOP9.WindowRange2

open PackedPLUCert

/-- Check the PLU witnesses for a list of (not necessarily consecutive) shifts. -/
def checkCerts (n : ℕ) : List (ℕ × PackedPLUCert) → Bool
  | [] => true
  | (k, cert) :: rest => cert.check modulus n k && checkCerts n rest

theorem certsSound (n : ℕ) (cs : List (ℕ × PackedPLUCert))
    (h : checkCerts n cs = true) :
    ∀ k ∈ cs.map Prod.fst, (hankel n k).det ≠ 0 := by
  induction cs with
  | nil => simp
  | cons c cs ih =>
    obtain ⟨j, cert⟩ := c
    simp only [checkCerts, Bool.and_eq_true] at h
    intro k hk
    simp only [List.map_cons, List.mem_cons] at hk
    rcases hk with rfl | hk
    · exact blockSound n k (k + 1) [cert] rfl (by simpa [checkBlock] using h.1)
        k (Nat.le_refl _) (Nat.lt_succ_self _)
    · exact ih h.2 k hk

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

private def checkAllowed (extra : List ℕ) : ℕ → ℕ → Bool
  | 0, _ => true
  | count + 1, j => (j ≤ 200 || extra.contains j) && checkAllowed extra count (j + 1)

private theorem checkAllowed_sound {extra : List ℕ} {count j : ℕ}
    (h : checkAllowed extra count j = true) (d : ℕ) (hd : d < count) :
    j + d ≤ 200 ∨ j + d ∈ extra := by
  induction count generalizing j d with
  | zero => omega
  | succ count ih =>
    simp only [checkAllowed, Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq,
      List.contains_iff_mem] at h
    cases d with
    | zero => simpa using h.1
    | succ d => simpa only [Nat.add_succ, Nat.succ_add] using ih h.2 d (by omega)

/-- A run maps `count` starting positions to consecutive representatives from `j`.
One window comparison certifies the whole run, including the final window's tail. -/
def checkCover (n : ℕ) (extra : List ℕ) : ℕ → List (ℕ × ℕ) → Bool
  | _, [] => true
  | k, (j, count) :: rest => checkAllowed extra count j &&
      (k == j || checkWindow (2 * n - 1 + (count - 1)) k j) &&
      checkCover n extra (k + count) rest

/-- Number of starting positions represented by the runs. -/
def coverWidth : List (ℕ × ℕ) → ℕ
  | [] => 0
  | (_, count) :: rest => count + coverWidth rest

theorem coverSound (n lo hi : ℕ) (extra : List ℕ) (reps : List (ℕ × ℕ))
    (hlen : lo + coverWidth reps = hi) (h : checkCover n extra lo reps = true) :
    ∀ k, lo ≤ k → k < hi →
      ∃ j, (j ≤ 200 ∨ j ∈ extra) ∧ hankel n k = hankel n j := by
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

end ShallitOP9.WindowRange2
