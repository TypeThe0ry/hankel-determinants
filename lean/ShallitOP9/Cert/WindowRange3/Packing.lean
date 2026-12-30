import ShallitOP9

namespace ShallitOP9.WindowRange3

private def encode (b : ℕ) : (n : ℕ) → (Fin n → ℕ) → ℕ
  | 0, _ => 0
  | n + 1, f => Nat.add (f 0) (Nat.mul b (encode b n fun j => f j.succ))

private theorem encode_add (b n : ℕ) (f g : Fin n → ℕ) :
    encode b n (fun j => f j + g j) = encode b n f + encode b n g := by
  induction n with
  | zero => simp [encode]
  | succ n ih =>
    change f 0 + g 0 + b * encode b n (fun j => f j.succ + g j.succ) = _
    rw [ih]
    change _ = f 0 + b * encode b n (fun j => f j.succ) +
      (g 0 + b * encode b n (fun j => g j.succ))
    rw [Nat.mul_add]
    ac_rfl

private theorem encode_mul (b n x : ℕ) (f : Fin n → ℕ) :
    encode b n (fun j => x * f j) = x * encode b n f := by
  induction n with
  | zero => simp [encode]
  | succ n ih =>
    change x * f 0 + b * encode b n (fun j => x * f j.succ) =
      x * (f 0 + b * encode b n (fun j => f j.succ))
    rw [ih, Nat.mul_add, Nat.mul_left_comm b x]

private theorem encode_sum {ι : Type*} (b n : ℕ) (s : Finset ι) (f : ι → Fin n → ℕ) :
    encode b n (fun j => ∑ i ∈ s, f i j) = ∑ i ∈ s, encode b n (f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => induction n <;> simp_all [encode]
  | insert i s hi ih => simp [Finset.sum_insert hi, ← ih, ← encode_add]

/-- The `j`th base-`b` digit of a natural number. -/
def digit (b x j : ℕ) : ℕ := x / b ^ j % b

private theorem digit_encode {b n : ℕ} (hb : 0 < b) (f : Fin n → ℕ)
    (hf : ∀ j, f j < b) (j : Fin n) : digit b (encode b n f) j.val = f j := by
  induction n with
  | zero => exact j.elim0
  | succ n ih =>
    refine Fin.cases ?_ (fun i => ?_) j
    · simp [digit, encode, Nat.mod_eq_of_lt (hf 0)]
    · change (f 0 + b * encode b n (fun j => f j.succ)) / b ^ (i.val + 1) % b = f i.succ
      rw [pow_succ, Nat.mul_comm (b ^ i.val) b, ← Nat.div_div_eq_div_mul,
        Nat.add_mul_div_left _ _ hb, Nat.div_eq_of_lt (hf 0), Nat.zero_add]
      exact ih (fun j => f j.succ) (fun j => hf j.succ) i

private theorem encode_digit (b x n : ℕ) :
    encode b n (fun j => digit b x j.val) = x % b ^ n := by
  induction n generalizing x with
  | zero => simp [encode, Nat.mod_one]
  | succ n ih =>
    have he : (fun j : Fin n => digit b x j.succ.val) =
        (fun j : Fin n => digit b (x / b) j.val) := by
      funext j
      simp only [digit, Fin.val_succ, Nat.div_div_eq_div_mul, pow_succ']
    change x / b ^ 0 % b + b * encode b n (fun j => digit b x j.succ.val) = _
    rw [pow_zero, Nat.div_one, he, ih, pow_succ', Nat.mod_mul]

/-- Natural-valued sequence used by the evaluator. -/
def value (k : ℕ) : ℕ := Nat.succ (letter k).val

private theorem value_lt (k : ℕ) : value k < 5 := by
  have := (letter k).isLt
  unfold value
  omega

/-- The length-`m` window at `k`, encoded in base `b`. -/
def pack (b : ℕ) : ℕ → ℕ → ℕ
  | 0, _ => 0
  | m + 1, k => Nat.add (value k) (Nat.mul b (pack b m (Nat.succ k)))

private theorem pack_eq (b m k : ℕ) : pack b m k = encode b m (fun i => value (k + i.val)) := by
  induction m generalizing k with
  | zero => rfl
  | succ m ih =>
    change value k + b * pack b m (k + 1) =
      value k + b * encode b m (fun i => value (k + (i.val + 1)))
    rw [ih]
    simp only [Nat.add_right_comm k 1, Nat.add_assoc]

theorem digit_pack {b m k j : ℕ} (hb : 4 < b) (hj : j < m) :
    digit b (pack b m k) j = value (k + j) := by
  rw [pack_eq]
  exact digit_encode (by omega) _ (fun i => lt_of_lt_of_le (value_lt _) hb) ⟨j, hj⟩

theorem digit_div (b x i j : ℕ) : digit b (x / b ^ i) j = digit b x (i + j) := by
  simp only [digit, Nat.div_div_eq_div_mul, pow_add]

set_option linter.unusedVariables false in
/-- Evaluate all `rows` dot products together. Shifting the window right one
base-`b` digit advances to the next column of the Hankel matrix. -/
def packedMul (b cutoff p : ℕ) : ℕ → ℕ → List ℕ → ℕ
  | n + 1, w, x :: xs =>
    Nat.add (Nat.mul (Nat.mod x p) (Nat.mod w cutoff))
      (packedMul b cutoff p n (Nat.div w b) xs)
  | _, _, _ => 0

private theorem packedMul_eq (b rows p cols w : ℕ) (xs : List ℕ) :
    packedMul b (b ^ rows) p cols w xs =
      ∑ j : Fin cols, (xs.getD j.val 0 % p) * (w / b ^ j.val % b ^ rows) := by
  induction cols generalizing w xs with
  | zero => simp [packedMul]
  | succ cols ih =>
    cases xs with
    | nil => simp [packedMul]
    | cons x xs =>
      rw [Fin.sum_univ_succ]
      change x % p * (w % b ^ rows) + packedMul b (b ^ rows) p cols (w / b) xs = _
      simp only [ih, Fin.val_zero, pow_zero, Nat.div_one, List.getD_cons_zero, Fin.val_succ,
        List.getD_cons_succ, Nat.div_div_eq_div_mul, pow_succ']

/-- Each output digit is an entire row dot product, provided the base leaves
room for the sum of all products before reduction modulo `p`. -/
theorem digit_packedMul (b rows cols p m k : ℕ) (xs : List ℕ) (i : Fin rows)
    (hb : 4 < b) (hcarry : cols * (p * 4) < b) (hp : 0 < p) (hlen : rows + cols ≤ m + 1) :
    digit b (packedMul b (b ^ rows) p cols (pack b m k) xs) i.val =
      ∑ j : Fin cols, (xs.getD j.val 0 % p) * value (k + (i.val + j.val)) := by
  rw [packedMul_eq]
  simp_rw [← encode_digit b _ rows, ← encode_mul, ← encode_sum]
  have hentry (i : Fin rows) (j : Fin cols) :
      digit b (pack b m k / b ^ j.val) i.val = value (k + (i.val + j.val)) := by
    rw [digit_div, digit_pack hb (by have := i.isLt; have := j.isLt; omega), Nat.add_comm j.val]
  simp_rw [hentry]
  apply digit_encode (by omega)
  intro i
  apply lt_of_le_of_lt _ hcarry
  calc
    _ ≤ ∑ _j : Fin cols, p * 4 := Finset.sum_le_sum fun j _ =>
      Nat.mul_le_mul (Nat.le_of_lt (Nat.mod_lt _ hp)) (by have := value_lt (k + (i.val + j.val)); omega)
    _ = _ := by simp

end ShallitOP9.WindowRange3
