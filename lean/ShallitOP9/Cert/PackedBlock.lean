import ShallitOP9.Cert.Packed

namespace ShallitOP9.PackedPLUCert

/-- Prime used by the certificate generator. -/
abbrev modulus : ℕ := 1000000007

set_option maxHeartbeats 0 in
set_option maxRecDepth 100000 in
private theorem modulus_prime : Nat.Prime modulus := by norm_num [modulus]

/-- Check consecutive shifts from `k`, one per list entry. -/
def checkBlock (n : ℕ) (k : ℕ) : List PackedPLUCert → Bool
  | [] => true
  | c :: cs => c.check modulus n k && checkBlock n (k + 1) cs

theorem blockSound (n k stop : ℕ) (cs : List PackedPLUCert)
    (hlen : k + cs.length = stop) (h : checkBlock n k cs = true) :
    ∀ j, k ≤ j → j < stop → (hankel n j).det ≠ 0 := by
  subst stop
  induction cs generalizing k with
  | nil => simp only [List.length_nil, Nat.add_zero]; omega
  | cons c cs ih =>
    simp only [checkBlock, Bool.and_eq_true, List.length_cons] at *
    intro j hlo hhi
    by_cases he : j = k
    · subst j
      exact c.sound modulus n k modulus_prime h.1
    · exact ih (k + 1) h.2 j (by omega) (by omega)

end ShallitOP9.PackedPLUCert
