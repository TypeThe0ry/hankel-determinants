import ShallitOP9.Cert.WindowRange2
import ShallitOP9.Cert.WindowRange2High

namespace ShallitOP9

/-- Every Hankel determinant of order at most sixteen is nonzero at every shift. -/
theorem hankel_det_ne_zero_all_k_le16 (n : ℕ) (hn : n ≤ 16) (k : ℕ) :
    (hankel n k).det ≠ 0 := by
  by_cases hsmall : n ≤ 8
  · exact hankel_det_ne_zero_all_k_le8 n hsmall k
  obtain ⟨j, hj, hwindow⟩ := window_cover (2 * n - 1) (by omega) k
  rw [hankel_eq_of_window hwindow]
  by_cases hrect : j ≤ 200
  · exact hankel_det_ne_zero_range n j (by omega) hrect
  · exact WindowRange2.suffix_le16 n j (by omega) hn (by omega) hj

/-- Every Hankel determinant of order at most twenty-four is nonzero at every shift. -/
theorem hankel_det_ne_zero_all_k_le24 (n : ℕ) (hn : n ≤ 24) (k : ℕ) :
    (hankel n k).det ≠ 0 := by
  by_cases hsmall : n ≤ 16
  · exact hankel_det_ne_zero_all_k_le16 n hsmall k
  obtain ⟨j, hj, hwindow⟩ := window_cover (2 * n - 1) (by omega) k
  rw [hankel_eq_of_window hwindow]
  by_cases hrect : j ≤ 200
  · exact hankel_det_ne_zero_range n j hn hrect
  · exact WindowRange2.suffix_le24 n j (by omega) hn (by omega) hj

end ShallitOP9
