import Mathlib
open Polynomial

namespace ShallitOP9

variable {K : Type*} [Field K]

/-- core identity in `AdjoinRoot (X^n-1)`. -/
theorem key_identity (n : ℕ) (hn : 0 < n) (h : ℕ → K)
    (hper : ∀ m, m + 2 ≤ n → h (m + n) = h m) (x : Fin n → K) :
    AdjoinRoot.root (X ^ n - 1 : K[X]) *
      ((∑ m : Fin n, AdjoinRoot.of _ (h m) * AdjoinRoot.root (X ^ n - 1 : K[X]) ^ (m : ℕ)) *
       (∑ s : Fin n, AdjoinRoot.of _ (x (Fin.rev s)) * AdjoinRoot.root (X ^ n - 1 : K[X]) ^ (s : ℕ)))
    = ∑ p : Fin n, (AdjoinRoot.of _ (∑ q : Fin n, h (p + q) * x q)) *
        AdjoinRoot.root (X ^ n - 1 : K[X]) ^ (p : ℕ) := by
  sorry

end ShallitOP9
