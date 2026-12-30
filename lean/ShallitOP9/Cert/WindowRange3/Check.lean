import ShallitOP9.Cert.WindowRange3.Sound
import ShallitOP9.Cert.WindowRange3.Packing

namespace ShallitOP9.WindowRange3

open Matrix

/-- A modulus and the two coefficient vectors in `det_ne_zero_of_mulVec`. -/
structure Cert where
  p : ℕ
  last : List ℕ
  next : List ℕ

private def allowed (p : ℕ) : Bool := p == 65521 || p == 65537 || p == 1000000007

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem prime_of_allowed {p : ℕ} (h : allowed p = true) : p.Prime := by
  simp only [allowed, Bool.or_eq_true, beq_iff_eq] at h
  rcases h with (rfl | rfl) | rfl <;> norm_num

private def base (p n : ℕ) : ℕ := Nat.succ (Nat.mul n (Nat.mul p 4))

private def checkDigits (b p n : ℕ) : ℕ → ℕ → ℕ → ℕ → Bool
  | 0, _, _, _ => true
  | r + 1, x, y, z =>
    let last := Nat.beq r 0
    Nat.beq (Nat.mod (Nat.mod x b) p) (bif last then 1 else 0) &&
    Nat.beq (Nat.mod (Nat.mod y b) p) (bif last then 0 else Nat.mod (Nat.mod z b) p) &&
    checkDigits b p n r (Nat.div x b) (Nat.div y b) (Nat.div z b)

/-- Check all dot products for each witness with packed natural arithmetic. -/
def Cert.check (d k : ℕ) (c : Cert) : Bool :=
  allowed c.p &&
    let n := Nat.succ d
    let b := base c.p n
    let cutoff := Nat.pow b n
    let w := pack b (Nat.succ (Nat.mul 2 d)) k
    checkDigits b c.p n n (packedMul b cutoff c.p n w c.last)
      (packedMul b cutoff c.p n w c.next) (Nat.div w cutoff)

private theorem checkDigits_sound {b p n r x y z : ℕ} (h : checkDigits b p n r x y z = true)
    (i : Fin r) :
    digit b x i.val % p = (if i.val + 1 = r then 1 else 0) ∧
    digit b y i.val % p = (if i.val + 1 = r then 0 else digit b z i.val % p) := by
  induction r generalizing x y z with
  | zero => exact i.elim0
  | succ r ih =>
    simp only [checkDigits, Bool.and_eq_true, Nat.beq_eq] at h
    refine Fin.cases ?_ (fun j => ?_) i
    · have hh := h.1
      change x % b % p = (bif Nat.beq r 0 then 1 else 0) ∧
        y % b % p = (bif Nat.beq r 0 then 0 else z % b % p) at hh
      cases r <;> simpa [digit] using hh
    · have he : digit b (x / b) j.val = digit b x j.succ.val := by
        simpa [Nat.add_comm 1] using digit_div b x 1 j.val
      have hf : digit b (y / b) j.val = digit b y j.succ.val := by
        simpa [Nat.add_comm 1] using digit_div b y 1 j.val
      have hg : digit b (z / b) j.val = digit b z j.succ.val := by
        simpa [Nat.add_comm 1] using digit_div b z 1 j.val
      have hh := ih (x := x / b) (y := y / b) (z := z / b) h.2 j
      simpa only [he, hf, hg, Fin.val_succ, Nat.add_right_cancel_iff] using hh

/-- A kernel-checked pair of witnesses implies a nonzero integer Hankel determinant. -/
theorem Cert.sound (d k : ℕ) (c : Cert) (h : c.check d k = true) :
    (hankel (d + 1) k).det ≠ 0 := by
  obtain ⟨hp, h⟩ := (Bool.and_eq_true _ _).mp h
  let _ : Fact c.p.Prime := ⟨prime_of_allowed hp⟩
  let φ : ℤ →+* ZMod c.p := Int.castRingHom (ZMod c.p)
  have hp0 : 0 < c.p := (prime_of_allowed hp).pos
  let n := d + 1
  let b := base c.p n
  let w := pack b (2 * d + 1) k
  have hb : 4 < b := by
    have hm := Nat.mul_le_mul (show 1 ≤ n by omega) (show 1 ≤ c.p by omega)
    simp only [one_mul] at hm
    change 4 < n * (c.p * 4) + 1
    rw [← Nat.mul_assoc]
    omega
  have hcarry : n * (c.p * 4) < b := Nat.lt_succ_self _
  have hlen : n + n ≤ 2 * d + 1 + 1 := by dsimp [n]; omega
  change checkDigits b c.p n n (packedMul b (b ^ n) c.p n w c.last)
    (packedMul b (b ^ n) c.p n w c.next) (w / b ^ n) = true at h
  have hd (xs : List ℕ) (i : Fin n) :
      (digit b (packedMul b (b ^ n) c.p n w xs) i.val : ZMod c.p) =
        ∑ j : Fin n, (value (k + (i.val + j.val)) : ZMod c.p) * (xs.getD j.val 0 : ZMod c.p) := by
    rw [digit_packedMul b n n c.p (2 * d + 1) k xs i hb hcarry hp0 hlen, Nat.cast_sum]
    simp only [Nat.cast_mul, ZMod.natCast_mod, mul_comm]
  have hnz : (φ.mapMatrix (hankel (d + 1) k)).det ≠ 0 := by
    have heq : φ.mapMatrix (hankel (d + 1) k) =
        Matrix.of (fun (i j : Fin (d + 1)) => (value (k + (i.val + j.val)) : ZMod c.p)) := by
      ext i j
      simp [φ, hankel, a, value, Nat.add_assoc]
    rw [heq]
    refine det_ne_zero_of_mulVec d (fun j => (value (k + j) : ZMod c.p))
      (fun i => (c.last.getD i.val 0 : ZMod c.p)) (fun i => (c.next.getD i.val 0 : ZMod c.p)) ?_ ?_
    · funext i
      change (∑ j : Fin (d + 1), (value (k + (i.val + j.val)) : ZMod c.p) *
        (c.last.getD j.val 0 : ZMod c.p)) = _
      rw [← hd c.last i]
      have he := (checkDigits_sound h i).1
      have hz := congrArg (fun m : ℕ => (m : ZMod c.p)) he
      have hi : i.val + 1 = d + 1 ↔ i = Fin.last d := by
        rw [Fin.ext_iff, Fin.val_last]; omega
      dsimp only [n] at hz
      simp only [hi] at hz
      by_cases he : i = Fin.last d <;> simpa [Pi.single_apply, he] using hz
    · funext i
      change (∑ j : Fin (d + 1), (value (k + (i.val + j.val)) : ZMod c.p) *
        (c.next.getD j.val 0 : ZMod c.p)) = _
      rw [← hd c.next i]
      have he := (checkDigits_sound h i).2
      have hz := congrArg (fun m : ℕ => (m : ZMod c.p)) he
      have hi : i.val + 1 = d + 1 ↔ i = Fin.last d := by
        rw [Fin.ext_iff, Fin.val_last]; omega
      dsimp only [n] at hz
      simp only [hi] at hz
      by_cases hlast : i = Fin.last d
      · simpa [hlast] using hz
      · have hi' : i.val < d := by
          have hh := i.isLt
          have hn' : i.val ≠ d := by
            intro e
            exact hlast (Fin.ext (e.trans (Fin.val_last d).symm))
          omega
        have hz' : digit b (w / b ^ n) i.val = value (k + (i.val + n)) := by
          rw [digit_div, digit_pack hb (by dsimp [n]; omega), Nat.add_comm n]
        simpa [hlast, hz', n] using hz
  intro hz
  exact hnz (by rw [← φ.map_det, hz, map_zero])

def checkCerts (d : ℕ) : List (ℕ × Cert) → Bool
  | [] => true
  | (k, c) :: cs => c.check d k && checkCerts d cs

theorem certsSound (d : ℕ) (cs : List (ℕ × Cert)) (h : checkCerts d cs = true) :
    ∀ k ∈ cs.map Prod.fst, (hankel (d + 1) k).det ≠ 0 := by
  induction cs with
  | nil => simp
  | cons c cs ih =>
    obtain ⟨j, cert⟩ := c
    obtain ⟨hj, htail⟩ := (Bool.and_eq_true _ _).mp h
    intro k hk
    simp only [List.map_cons, List.mem_cons] at hk
    rcases hk with rfl | hk
    · exact cert.sound d k hj
    · exact ih htail k hk

end ShallitOP9.WindowRange3
