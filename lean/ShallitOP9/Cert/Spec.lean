import Mathlib
import ShallitOP9

namespace ShallitOP9

/-- A proposed row permutation and PLU factors modulo `p`. The checker verifies that
`perm` is injective; no inverse or noncomputable data is needed to run it. -/
structure PLUCert (p n : ℕ) where
  perm : Fin n → Fin n
  L : Matrix (Fin n) (Fin n) ℤ
  U : Matrix (Fin n) (Fin n) ℤ

/-- Read literal certificate data. Missing entries default to zero; an out-of-range row
index wraps as a `Fin n`. Only the resulting matrices and row map are certified. -/
def PLUCert.ofLists (p n : ℕ) (perm : List ℕ) (L U : List (List ℤ)) : PLUCert p n where
  perm i := ⟨perm[i.val]?.getD 0 % n, Nat.mod_lt _ (Nat.zero_lt_of_lt i.isLt)⟩
  L i j := ((L[i.val]?.getD [])[j.val]?).getD 0
  U i j := ((U[i.val]?.getD [])[j.val]?).getD 0

private def allFin (n : ℕ) (f : Fin n → Bool) : Bool := (List.finRange n).all f

private theorem allFin_eq_true {n : ℕ} {f : Fin n → Bool} :
    allFin n f = true ↔ ∀ i, f i = true := by
  constructor
  · intro h i
    exact List.all_eq_true.mp h i (List.mem_finRange i)
  · intro h
    exact List.all_eq_true.mpr fun i _ => h i

private def dot {n : ℕ} (L U : Matrix (Fin n) (Fin n) ℤ) (i j : Fin n) : ℤ :=
  (List.ofFn fun t => L i t * U t j).sum

/-- Check a row permutation, triangular factors, nonzero pivots, and the product
entrywise. Arithmetic stays in `Int` until the soundness proof. -/
def PLUCert.check (p n k : ℕ) (c : PLUCert p n) : Bool :=
  allFin n fun i =>
    (c.L i i == 1) && !(c.U i i % (p : ℤ) == 0) &&
    allFin n fun j =>
      (!(c.perm i == c.perm j) || (i == j)) &&
      (if i < j then c.L i j == 0 else true) &&
      (if j < i then c.U i j == 0 else true) &&
      (hankel n k (c.perm i) j % (p : ℤ) == dot c.L c.U i j % (p : ℤ))

/-- A passing certificate proves that the integer determinant is nonzero. -/
theorem PLUCert.sound (p n k : ℕ) (hp : p.Prime) (c : PLUCert p n)
    (h : c.check p n k = true) : (hankel n k).det ≠ 0 := by
  let _ : Fact p.Prime := ⟨hp⟩
  let φ : ℤ →+* ZMod p := Int.castRingHom (ZMod p)
  simp only [PLUCert.check, allFin_eq_true, Bool.and_eq_true, Bool.or_eq_true,
    Bool.not_eq_true', beq_iff_eq] at h
  have hLdiag (i : Fin n) : c.L i i = 1 := (h i).1.1
  have hUdiag (i : Fin n) : c.U i i % (p : ℤ) ≠ 0 := by simpa using (h i).1.2
  have hentry (i j : Fin n) := (h i).2 j
  have hinj : Function.Injective c.perm := by
    intro i j hij
    simpa [hij] using (hentry i j).1.1.1
  let π : Equiv.Perm (Fin n) := Equiv.ofBijective c.perm
    (Finite.injective_iff_bijective.mp hinj)
  have hL : (φ.mapMatrix c.L).IsLowerTriangular := by
    intro i j hij
    change i < j at hij
    have hz : c.L i j = 0 := by simpa only [hij, ↓reduceIte, beq_iff_eq] using (hentry i j).1.1.2
    change φ (c.L i j) = 0
    rw [hz, map_zero]
  have hU : (φ.mapMatrix c.U).IsUpperTriangular := by
    intro i j hij
    change j < i at hij
    have hz : c.U i j = 0 := by simpa only [hij, ↓reduceIte, beq_iff_eq] using (hentry i j).1.2
    change φ (c.U i j) = 0
    rw [hz, map_zero]
  have hprod : (φ.mapMatrix (hankel n k)).submatrix π id =
      φ.mapMatrix c.L * φ.mapMatrix c.U := by
    ext i j
    change φ (hankel n k (c.perm i) j) = _
    calc
      _ = φ (dot c.L c.U i j) := (ZMod.intCast_eq_intCast_iff _ _ _).2 (hentry i j).2
      _ = _ := by simp [dot, List.sum_ofFn, Matrix.mul_apply, map_sum, map_mul]
  have hdL : (φ.mapMatrix c.L).det = 1 := by
    rw [Matrix.det_of_isLowerTriangular _ hL]
    simp [hLdiag]
  have hdU : (φ.mapMatrix c.U).det ≠ 0 := by
    apply hU.det_ne_zero_iff.mpr
    intro i
    change φ (c.U i i) ≠ 0
    intro hz
    rw [← map_zero φ] at hz
    exact hUdiag i (by simpa [Int.ModEq] using (ZMod.intCast_eq_intCast_iff _ _ _).1 hz)
  intro hz
  have hzero : (φ.mapMatrix (hankel n k)).det = 0 := by
    rw [← φ.map_det, hz, map_zero]
  have hd := congrArg Matrix.det hprod
  rw [Matrix.det_permute, Matrix.det_mul, hzero, mul_zero, hdL, one_mul] at hd
  exact hdU hd.symm

end ShallitOP9
