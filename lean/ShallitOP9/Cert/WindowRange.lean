/- Generated with ../tools/gen_nat_plu_certs.py helpers for n=6..8, k=201..383, block size 32, proof size 8. -/
import ShallitOP9.Cert.WindowRange.N06K201
import ShallitOP9.Cert.WindowRange.N06K233
import ShallitOP9.Cert.WindowRange.N06K265
import ShallitOP9.Cert.WindowRange.N06K297
import ShallitOP9.Cert.WindowRange.N06K329
import ShallitOP9.Cert.WindowRange.N06K361
import ShallitOP9.Cert.WindowRange.N07K201
import ShallitOP9.Cert.WindowRange.N07K233
import ShallitOP9.Cert.WindowRange.N07K265
import ShallitOP9.Cert.WindowRange.N07K297
import ShallitOP9.Cert.WindowRange.N07K329
import ShallitOP9.Cert.WindowRange.N07K361
import ShallitOP9.Cert.WindowRange.N08K201
import ShallitOP9.Cert.WindowRange.N08K233
import ShallitOP9.Cert.WindowRange.N08K265
import ShallitOP9.Cert.WindowRange.N08K297
import ShallitOP9.Cert.WindowRange.N08K329
import ShallitOP9.Cert.WindowRange.N08K361

namespace ShallitOP9

open PackedPLUCert

theorem window_row_6 (k : ℕ) (hlo : 201 ≤ k) (hhi : k < 384) :
    (hankel 6 k).det ≠ 0 := by
  by_cases h233 : k < 233
  · exact block_6_201 k hlo h233
  by_cases h265 : k < 265
  · exact block_6_233 k (Nat.le_of_not_gt h233) h265
  by_cases h297 : k < 297
  · exact block_6_265 k (Nat.le_of_not_gt h265) h297
  by_cases h329 : k < 329
  · exact block_6_297 k (Nat.le_of_not_gt h297) h329
  by_cases h361 : k < 361
  · exact block_6_329 k (Nat.le_of_not_gt h329) h361
  exact block_6_361 k (Nat.le_of_not_gt h361) hhi

theorem window_row_7 (k : ℕ) (hlo : 201 ≤ k) (hhi : k < 384) :
    (hankel 7 k).det ≠ 0 := by
  by_cases h233 : k < 233
  · exact block_7_201 k hlo h233
  by_cases h265 : k < 265
  · exact block_7_233 k (Nat.le_of_not_gt h233) h265
  by_cases h297 : k < 297
  · exact block_7_265 k (Nat.le_of_not_gt h265) h297
  by_cases h329 : k < 329
  · exact block_7_297 k (Nat.le_of_not_gt h297) h329
  by_cases h361 : k < 361
  · exact block_7_329 k (Nat.le_of_not_gt h329) h361
  exact block_7_361 k (Nat.le_of_not_gt h361) hhi

theorem window_row_8 (k : ℕ) (hlo : 201 ≤ k) (hhi : k < 384) :
    (hankel 8 k).det ≠ 0 := by
  by_cases h233 : k < 233
  · exact block_8_201 k hlo h233
  by_cases h265 : k < 265
  · exact block_8_233 k (Nat.le_of_not_gt h233) h265
  by_cases h297 : k < 297
  · exact block_8_265 k (Nat.le_of_not_gt h265) h297
  by_cases h329 : k < 329
  · exact block_8_297 k (Nat.le_of_not_gt h297) h329
  by_cases h361 : k < 361
  · exact block_8_329 k (Nat.le_of_not_gt h329) h361
  exact block_8_361 k (Nat.le_of_not_gt h361) hhi


end ShallitOP9
