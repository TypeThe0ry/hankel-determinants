import ShallitOP9

namespace ShallitOP9.WindowRange3

open Matrix

/-- Two column-space witnesses suffice for nonsingularity of a Hankel matrix.
The first is for the last coordinate vector. The second is for the next
Hankel column with its last entry set to zero. -/
theorem det_ne_zero_of_mulVec {F : Type*} [Field F] (d : ℕ) (s : ℕ → F)
    (x y : Fin (d + 1) → F)
    (hx : (Matrix.of (fun (i j : Fin (d + 1)) => s (i.val + j.val))) *ᵥ x =
      Pi.single (Fin.last d) 1)
    (hy : (Matrix.of (fun (i j : Fin (d + 1)) => s (i.val + j.val))) *ᵥ y =
      fun i => if i = Fin.last d then 0 else s (i.val + (d + 1))) :
    (Matrix.of (fun (i j : Fin (d + 1)) => s (i.val + j.val))).det ≠ 0 := by
  let H : Matrix (Fin (d + 1)) (Fin (d + 1)) F := Matrix.of fun i j => s (i.val + j.val)
  change H *ᵥ x = _ at hx
  change H *ᵥ y = _ at hy
  change H.det ≠ 0
  have hsym : Hᵀ = H := by
    ext i j
    exact congrArg s (Nat.add_comm j.val i.val)
  have horth (v w : Fin (d + 1) → F) (hv : H *ᵥ v = 0) : v ⬝ᵥ (H *ᵥ w) = 0 := by
    rw [dotProduct_mulVec, ← hsym, vecMul_transpose, hv, zero_dotProduct]
  have hlast (v : Fin (d + 1) → F) (hv : H *ᵥ v = 0) : v (Fin.last d) = 0 := by
    simpa only [hx, dotProduct_single_one] using horth v x hv
  let shift (v : Fin (d + 1) → F) : Fin (d + 1) → F := Fin.cons 0 (fun j => v j.castSucc)
  have hshift (v : Fin (d + 1) → F) (hv : H *ᵥ v = 0) : H *ᵥ shift v = 0 := by
    have hsum (i : Fin (d + 1)) : (H *ᵥ shift v) i =
        ∑ j : Fin d, s (i.val + (j.val + 1)) * v j.castSucc := by
      simp [mulVec, dotProduct, Fin.sum_univ_succ, H, shift]
    funext i
    change (H *ᵥ shift v) i = 0
    rw [hsum]
    refine Fin.lastCases ?_ (fun i => ?_) i
    · have hz := horth v y hv
      rw [hy, dotProduct, Fin.sum_univ_castSucc] at hz
      simpa [Nat.add_comm, mul_comm, add_left_comm, add_assoc] using hz
    · have hz := congrFun hv i.succ
      simpa [mulVec, dotProduct, Fin.sum_univ_castSucc, H, hlast v hv,
        Nat.add_right_comm, Nat.add_assoc] using hz
  have hzero (i : Fin (d + 1)) : ∀ v : Fin (d + 1) → F, H *ᵥ v = 0 → v i = 0 := by
    induction i using Fin.reverseInduction with
    | last => exact hlast
    | cast i ih =>
      intro v hv
      simpa [shift] using ih (shift v) (hshift v hv)
  apply isUnit_iff_ne_zero.mp
  apply (Matrix.isUnit_iff_isUnit_det _).mp
  apply (Matrix.mulVec_injective_iff_isUnit).mp
  intro v w he
  have hz : H *ᵥ (v - w) = 0 := by rw [mulVec_sub, he, sub_self]
  funext i
  exact sub_eq_zero.mp (hzero i (v - w) hz)

end ShallitOP9.WindowRange3
