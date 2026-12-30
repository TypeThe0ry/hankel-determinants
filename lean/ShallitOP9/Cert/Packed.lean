import ShallitOP9.Cert.Spec

namespace ShallitOP9

/-- The rows of the upper factor are encoded as base-`n * p * p + 1` integers. -/
structure PackedPLUCert where
  perm : List ℕ
  lowerRows : List (List ℕ)
  upperRows : List ℕ

namespace PackedPLUCert

private def base (p n : ℕ) : ℕ := n * p * p + 1
private def rowIndex (c : PackedPLUCert) (i : ℕ) := c.perm.getD i 0
private def lower (c : PackedPLUCert) (i j : ℕ) := (c.lowerRows.getD i []).getD j 0
private def packed (c : PackedPLUCert) (i : ℕ) := c.upperRows.getD i 0

private def digit (b x j : ℕ) : ℕ := x / b ^ j % b
private def upper (p n : ℕ) (c : PackedPLUCert) (i j : ℕ) := digit (base p n) (c.packed i) j

private def encode (b : ℕ) : (n : ℕ) → (Fin n → ℕ) → ℕ
  | 0, _ => 0
  | n + 1, f => f 0 + b * encode b n (fun j => f j.succ)

private theorem encode_digit (b x n : ℕ) :
    encode b n (fun j => digit b x j.val) = x % b ^ n := by
  induction n generalizing x with
  | zero => simp [encode, Nat.mod_one]
  | succ n ih =>
    simp only [encode, digit, Fin.val_zero, pow_zero, Nat.div_one, Fin.val_succ]
    have he : (fun j : Fin n => x / b ^ (j.val + 1) % b) =
        (fun j : Fin n => digit b (x / b) j.val) := by
      funext j
      simp only [digit, Nat.div_div_eq_div_mul, pow_succ']
    rw [he, ih]
    rw [pow_succ', Nat.mod_mul]

private theorem digit_encode {b n : ℕ} (hb : 0 < b) (f : Fin n → ℕ)
    (hf : ∀ j, f j < b) (j : Fin n) : digit b (encode b n f) j.val = f j := by
  induction n with
  | zero => exact j.elim0
  | succ n ih =>
    refine Fin.cases ?_ (fun i => ?_) j
    · simp [digit, encode, Nat.mod_eq_of_lt (hf 0)]
    · simp only [digit, encode, Fin.val_succ, pow_succ, ← Nat.div_div_eq_div_mul]
      rw [Nat.div_div_eq_div_mul, Nat.mul_comm (b ^ i.val) b, ← Nat.div_div_eq_div_mul,
        Nat.add_mul_div_left _ _ hb, Nat.div_eq_of_lt (hf 0), Nat.zero_add]
      exact ih (fun j => f j.succ) (fun j => hf j.succ) i

private theorem encode_add (b n : ℕ) (f g : Fin n → ℕ) :
    encode b n (fun j => f j + g j) = encode b n f + encode b n g := by
  induction n with
  | zero => simp [encode]
  | succ n ih =>
    simp only [encode, ih, Nat.mul_add]
    ac_rfl

private theorem encode_mul (b n x : ℕ) (f : Fin n → ℕ) :
    encode b n (fun j => x * f j) = x * encode b n f := by
  induction n with
  | zero => simp [encode]
  | succ n ih => simp [encode, ih, Nat.mul_add, Nat.mul_left_comm]

private theorem encode_sum {ι : Type*} (b n : ℕ) (s : Finset ι) (f : ι → Fin n → ℕ) :
    encode b n (fun j => ∑ i ∈ s, f i j) = ∑ i ∈ s, encode b n (f i) := by
  classical
  induction s using Finset.induction_on with
  | empty => induction n <;> simp_all [encode]
  | insert i s hi ih => simp [Finset.sum_insert hi, ← ih, ← encode_add]

/-- Dot product with a packed right-hand side. Missing inputs contribute zero. -/
private def combine : ℕ → List ℕ → List ℕ → ℕ
  | n + 1, x :: xs, y :: ys => Nat.add (Nat.mul x y) (combine n xs ys)
  | _, _, _ => 0

private theorem combine_eq_sum (n : ℕ) (xs ys : List ℕ) :
    combine n xs ys = ∑ t : Fin n, xs.getD t.val 0 * ys.getD t.val 0 := by
  induction n generalizing xs ys with
  | zero => simp [combine]
  | succ n ih =>
    cases xs <;> cases ys <;> simp [combine, Fin.sum_univ_succ, Fin.val_succ, ih]

private def product (n : ℕ) (c : PackedPLUCert) (i : ℕ) :=
  combine n (c.lowerRows.getD i []) c.upperRows

private theorem digit_product (p n : ℕ) (c : PackedPLUCert) (i : ℕ) (j : Fin n)
    (hL : ∀ t : Fin n, c.lower i t.val < p)
    (hU : ∀ t s : Fin n, c.upper p n t.val s.val < p)
    (hpack : ∀ t : Fin n, c.packed t.val < base p n ^ n) :
    digit (base p n) (c.product n i) j.val =
      ∑ t : Fin n, c.lower i t.val * c.upper p n t.val j.val := by
  have hencoded (t : Fin n) : encode (base p n) n (fun s => c.upper p n t.val s.val) =
      c.packed t.val := by
    change encode (base p n) n (fun s => digit (base p n) (c.packed t.val) s.val) = _
    rw [encode_digit, Nat.mod_eq_of_lt (hpack t)]
  have hprod : c.product n i = encode (base p n) n
      (fun j => ∑ t : Fin n, c.lower i t.val * c.upper p n t.val j.val) := by
    simp only [product, encode_sum, encode_mul, hencoded, combine_eq_sum, lower, packed]
  rw [hprod, digit_encode (by simp [base])]
  intro s
  apply Nat.lt_succ_of_le
  calc
    _ ≤ ∑ _t : Fin n, p * p := Finset.sum_le_sum fun t _ =>
      Nat.mul_le_mul (Nat.le_of_lt (hL t)) (Nat.le_of_lt (hU t s))
    _ = n * p * p := by simp [Nat.mul_assoc]

private def allNat (n : ℕ) (f : ℕ → Bool) : Bool := (List.range n).all f

private theorem allNat_eq_true {n : ℕ} {f : ℕ → Bool} :
    allNat n f = true ↔ ∀ i < n, f i = true := by simp [allNat, List.all_eq_true]

private def step (c b : ℕ) : ℕ :=
  match c with
  | 0 => bif Nat.beq b 0 then 0 else 1
  | 1 => bif Nat.beq b 0 then 1 else 2
  | 2 => bif Nat.beq b 0 then 0 else 3
  | _ => bif Nat.beq b 0 then 2 else 1

private theorem step_eq (c : Fin 4) (b : Fin 2) : step c.val b.val = (σ c b).val := by
  fin_cases c <;> fin_cases b <;> rfl

private def letterNatF : ℕ → ℕ → ℕ
  | 0, _ => 0
  | f + 1, t => bif Nat.beq t 0 then 0 else step (letterNatF f (Nat.div t 2)) (Nat.mod t 2)

private theorem letterNatF_eq (f t : ℕ) : letterNatF f t = (letterF f t).val := by
  induction f generalizing t with
  | zero => rfl
  | succ f ih =>
    by_cases ht : t = 0
    · subst t; rfl
    · have hb : Nat.beq t 0 = false := beq_eq_false_iff_ne.mpr ht
      simp only [letterNatF, hb, Bool.false_eq_true, cond_false, letterF, ht, ite_false]
      change step (letterNatF f (t / 2)) (t % 2) = _
      rw [ih]
      exact step_eq (letterF f (t / 2)) ⟨t % 2, Nat.mod_lt _ (by decide)⟩

private def hankelNat (t : ℕ) : ℕ := Nat.succ (letterNatF (Nat.succ t) t)

private theorem hankelNat_eq (t : ℕ) : hankelNat t = (letter t).val + 1 := by
  unfold hankelNat letter
  rw [letterNatF_eq]


/-- The low digits of the packed product are the unreduced dot products. -/
private def checkDigits (b p : ℕ) : ℕ → ℕ → ℕ → Bool
  | 0, _, _ => true
  | l + 1, k, x => Nat.beq (Nat.mod (hankelNat k) p) (Nat.mod (Nat.mod x b) p) &&
      checkDigits b p l (Nat.succ k) (Nat.div x b)

private theorem checkDigits_sound {b p n k x : ℕ} (h : checkDigits b p n k x = true)
    (j : Fin n) : hankelNat (k + j.val) % p = digit b x j.val % p := by
  induction n generalizing k x with
  | zero => exact j.elim0
  | succ n ih =>
    simp only [checkDigits, Bool.and_eq_true, Nat.beq_eq] at h
    obtain ⟨he, hr⟩ := h
    change hankelNat k % p = x % b % p at he
    change checkDigits b p n (k + 1) (x / b) = true at hr
    refine Fin.cases ?_ (fun i => ?_) j
    · simpa [digit] using he
    · simpa only [digit, Fin.val_succ, pow_succ', ← Nat.div_div_eq_div_mul,
        Nat.succ_add, Nat.add_succ] using ih hr i

private def checkUpper (b p i : ℕ) : ℕ → ℕ → ℕ → Bool
  | 0, _, _ => true
  | l + 1, j, x =>
    let d := Nat.mod x b
    Nat.blt d p && (bif Nat.blt j i then Nat.beq d 0 else true) &&
      (bif Nat.beq j i then d != 0 else true) &&
      checkUpper b p i l (Nat.succ j) (Nat.div x b)

private theorem checkUpper_sound {b p i n s x : ℕ} (h : checkUpper b p i n s x = true)
    (j : Fin n) :
    digit b x j.val < p ∧ (s + j.val < i → digit b x j.val = 0) ∧
      (s + j.val = i → digit b x j.val ≠ 0) := by
  induction n generalizing s x with
  | zero => exact j.elim0
  | succ n ih =>
    simp only [checkUpper, Bool.and_eq_true, Nat.blt_eq] at h
    obtain ⟨⟨⟨hlt, hz⟩, hn⟩, hr⟩ := h
    change x % b < p at hlt
    change checkUpper b p i n (s + 1) (x / b) = true at hr
    refine Fin.cases ?_ (fun t => ?_) j
    · simp only [digit, Fin.val_zero, pow_zero, Nat.div_one, Nat.add_zero]
      refine ⟨hlt, fun hsi => ?_, fun hsi => ?_⟩
      · have hb : Nat.blt s i = true := Nat.blt_eq.mpr hsi
        change (bif Nat.blt s i then x % b == 0 else true) = true at hz
        simpa [hb] using hz
      · subst s
        change (bif Nat.beq i i then x % b != 0 else true) = true at hn
        simpa using hn
    · simpa only [digit, Fin.val_succ, pow_succ', ← Nat.div_div_eq_div_mul,
        Nat.succ_add, Nat.add_succ] using ih hr t

/-- Check the permutation, triangular factors and packed row products using `Nat`. -/
def check (p n k : ℕ) (c : PackedPLUCert) : Bool :=
  let b := base p n
  allNat n fun i =>
    Nat.blt (c.rowIndex i) n && Nat.blt (c.packed i) (b ^ n) &&
    Nat.beq (c.lower i i) 1 && checkUpper b p i n 0 (c.packed i) &&
    (allNat n fun j =>
      ((c.rowIndex i != c.rowIndex j) || Nat.beq i j) &&
      Nat.blt (c.lower i j) p &&
      (bif Nat.blt i j then Nat.beq (c.lower i j) 0 else true)) &&
    checkDigits b p n (k + c.rowIndex i) (c.product n i)

private def toPLU (p n : ℕ) (c : PackedPLUCert) : PLUCert p n where
  perm i := ⟨c.rowIndex i.val % n, Nat.mod_lt _ (Nat.zero_lt_of_lt i.isLt)⟩
  L i j := c.lower i.val j.val
  U i j := c.upper p n i.val j.val

/-- A passing packed check passes the original integer checker. -/
theorem check_toPLU (p n k : ℕ) (c : PackedPLUCert) (h : c.check p n k = true) :
    (c.toPLU p n).check p n k = true := by
  simp only [check, allNat_eq_true, Bool.and_eq_true, Nat.blt_eq, Nat.beq_eq,
    bne_iff_ne, Bool.or_eq_true] at h
  have hperm (i : Fin n) : ((c.toPLU p n).perm i).val = c.rowIndex i.val :=
    Nat.mod_eq_of_lt (h i.val i.isLt).1.1.1.1.1
  have hrow (i j : Fin n) := (h i.val i.isLt).1.2 j.val j.isLt
  have hup (i j : Fin n) : c.upper p n i.val j.val < p ∧
      (j.val < i.val → c.upper p n i.val j.val = 0) ∧
      (j.val = i.val → c.upper p n i.val j.val ≠ 0) := by
    simpa only [upper, Nat.zero_add] using checkUpper_sound (h i.val i.isLt).1.1.2 j
  unfold PLUCert.check
  apply List.all_eq_true.mpr
  intro i _
  obtain ⟨⟨⟨⟨⟨_, _⟩, hL⟩, _⟩, _⟩, hd⟩ := h i.val i.isLt
  simp only [Bool.and_eq_true, Bool.not_eq_true', beq_iff_eq, beq_eq_false_iff_ne]
  refine ⟨⟨by change (↑(c.lower i.val i.val) : ℤ) = 1; exact_mod_cast hL, ?_⟩, ?_⟩
  · change (↑(c.upper p n i.val i.val) : ℤ) % (p : ℤ) ≠ 0
    rw [← Int.natCast_emod, Nat.mod_eq_of_lt (hup i i).1]
    exact_mod_cast (hup i i).2.2 rfl
  · apply List.all_eq_true.mpr
    intro j _
    obtain ⟨⟨hinj, _⟩, hlo⟩ := hrow i j
    simp only [Bool.and_eq_true, Bool.or_eq_true, Bool.not_eq_true', beq_iff_eq, beq_eq_false_iff_ne]
    refine ⟨⟨⟨?_, ?_⟩, ?_⟩, ?_⟩
    · rcases hinj with hn | he
      · exact Or.inl fun e => hn (by simpa only [hperm] using congrArg (fun x : Fin n => x.val) e)
      · exact Or.inr (Fin.ext he)
    · by_cases hij : i < j
      · have hb : Nat.blt i.val j.val = true := Nat.blt_eq.mpr hij
        have hz : c.lower i.val j.val = 0 := by simpa [hb] using hlo
        simp [hij, toPLU, hz]
      · simp [hij]
    · by_cases hij : j < i
      · simp [hij, toPLU, (hup i j).2.1 hij]
      · simp [hij]
    · change (a (k + ((c.toPLU p n).perm i).val + j.val)) % (p : ℤ) =
        (List.ofFn fun t : Fin n => (↑(c.lower i.val t.val) : ℤ) * ↑(c.upper p n t.val j.val)).sum % (p : ℤ)
      rw [hperm, List.sum_ofFn]
      have he := checkDigits_sound hd j
      rw [digit_product p n c i.val j (fun t => (hrow i t).1.2)
        (fun t s => (hup t s).1) (fun t => (h t.val t.isLt).1.1.1.1.2)] at he
      rw [hankelNat_eq] at he
      unfold a
      exact_mod_cast he

/-- Apply the original PLU soundness theorem to the packed checker. -/
theorem sound (p n k : ℕ) (hp : p.Prime) (c : PackedPLUCert) (h : c.check p n k = true) :
    (hankel n k).det ≠ 0 :=
  (c.toPLU p n).sound p n k hp (c.check_toPLU p n k h)

end PackedPLUCert
end ShallitOP9
