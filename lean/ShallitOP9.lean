/-
  Shallit Open Problem 9 — statement draft (Lean 4 + Mathlib).

  STATUS: written by hand, NOT YET COMPILED. First task of Phase 0 is to put this
  in a Lake project with a pinned Mathlib, make it compile, and check the
  `prefix_check` example below against the expected prefix 1223231423141232.

  Letters are coded as Fin 4 (letter c means the integer value c + 1).
  The morphism 1 → 12, 2 → 23, 3 → 14, 4 → 32 becomes
      0 ↦ [0,1], 1 ↦ [1,2], 2 ↦ [0,3], 3 ↦ [2,1].
  The fixed point starting with 1 satisfies letter (2i + b) = σ (letter i) b,
  i.e. a 2-automaton reading the binary digits of i from the most significant end.
-/
import Mathlib

namespace ShallitOP9

/-- The morphism on letters: `σ c b` is the `b`-th letter of the image of `c`. -/
def σ : Fin 4 → Fin 2 → Fin 4 :=
  ![![0, 1], ![1, 2], ![0, 3], ![2, 1]]

/-- Fuel-bounded recursion (structural, so `decide` can reduce it). -/
def letterF : ℕ → ℕ → Fin 4
  | 0, _ => 0
  | f + 1, i => if i = 0 then 0 else σ (letterF f (i / 2)) ⟨i % 2, Nat.mod_lt _ (by norm_num)⟩

/-- The `i`-th letter of the fixed point (0-indexed); `i` is enough fuel since `i/2 < i`. -/
def letter (i : ℕ) : Fin 4 := letterF (i + 1) i

theorem letterF_eq (i : ℕ) : ∀ f, i < f → letterF f i = letterF (i + 1) i := by
  induction i using Nat.strong_induction_on with
  | _ i ih =>
    intro f hf
    obtain ⟨f', rfl⟩ : ∃ f', f = f' + 1 := ⟨f - 1, by omega⟩
    by_cases hi : i = 0
    · subst hi; simp [letterF]
    · have h1 := ih (i / 2) (by omega) f' (by omega)
      have h2 := ih (i / 2) (by omega) i (by omega)
      simp only [letterF, hi, if_false]
      rw [h1, h2]

/-- The automatic recurrence `a_{2i+b} = σ(a_i)_b`. -/
theorem letter_double (i : ℕ) (b : Fin 2) (hi : 0 < i ∨ b = 1) :
    letter (2 * i + b) = σ (letter i) b := by
  have hne : 2 * i + (b : ℕ) ≠ 0 := by
    rcases hi with h | h
    · omega
    · subst h; simp
  have hb : (b : ℕ) < 2 := b.isLt
  unfold letter
  have h2 : (2 * i + (b:ℕ)) / 2 = i := by omega
  have h3 : (2 * i + (b:ℕ)) % 2 = b := by omega
  rw [show 2 * i + (b:ℕ) + 1 = (2 * i + b) + 1 from rfl]
  simp only [letterF, hne, if_false, h2]
  have := letterF_eq i (2 * i + b) (by omega)
  rw [this]
  congr 1
  exact Fin.ext h3


/-- u a u structure: `a_{2^j+m} = a_{2^{j+1}+m}` for `m < 2^j` (the window family of A6). -/
theorem pow2_shift (j : ℕ) : ∀ m, m < 2 ^ j → letter (2 ^ j + m) = letter (2 ^ (j + 1) + m) := by
  induction j with
  | zero => intro m hm; have : m = 0 := by omega
            subst this; decide
  | succ j ih =>
    intro m hm
    have hq : m / 2 < 2 ^ j := by rw [pow_succ] at hm; omega
    have hb : (⟨m % 2, Nat.mod_lt _ (by norm_num)⟩ : Fin 2).val = m % 2 := rfl
    have e1 : 2 ^ (j + 1) + m = 2 * (2 ^ j + m / 2) + (⟨m % 2, Nat.mod_lt _ (by norm_num)⟩ : Fin 2) := by
      rw [hb, pow_succ]; omega
    have e2 : 2 ^ (j + 1 + 1) + m = 2 * (2 ^ (j + 1) + m / 2) + (⟨m % 2, Nat.mod_lt _ (by norm_num)⟩ : Fin 2) := by
      rw [hb, pow_succ 2 (j+1), pow_succ]; omega
    rw [e1, e2, letter_double _ _ (Or.inl (by positivity)), letter_double _ _ (Or.inl (by positivity)), ih _ hq]


/-- The integer-valued sequence a_i ∈ {1,2,3,4}. -/
def a (i : ℕ) : ℤ := (letter i : ℕ) + 1

/-- Sanity check against Shallit's slide: 1223231423141232. -/
example : (List.range 16).map a = [1, 2, 2, 3, 2, 3, 1, 4, 2, 3, 1, 4, 1, 2, 3, 2] := by
  decide  -- if `decide` is too slow, try `native_decide` or `rfl`

/-- The n × n Hankel matrix starting at index k. -/
def hankel (n k : ℕ) : Matrix (Fin n) (Fin n) ℤ :=
  Matrix.of fun i j => a (k + i + j)

/-- Shallit's Open Problem 9 (strongest reading: all orders n, all shifts k). -/
theorem shallit_op9 : ∀ n k : ℕ, (hankel n k).det ≠ 0 := by
  sorry

end ShallitOP9
