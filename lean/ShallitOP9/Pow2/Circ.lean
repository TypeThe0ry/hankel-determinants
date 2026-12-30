import Mathlib
open Polynomial

namespace ShallitOP9

/-- Multiplication by the generating polynomial in the cyclic quotient,
with the vector coefficients in reverse order. -/
private theorem hankel_cyclic_sum {A : Type*} [CommRing A] {n : ℕ} (hn : 0 < n)
    (h : ℕ → ℚ) (hper : ∀ m, m + 2 ≤ n → h (m + n) = h m)
    (x : Fin n → ℚ) (c : ℚ →+* A) (r : A) (hr : r ^ n = 1) :
    r * ((∑ m : Fin n, c (h m) * r ^ (m : ℕ)) *
      (∑ s : Fin n, c (x s.rev) * r ^ (s : ℕ))) =
      ∑ p : Fin n, c (∑ q : Fin n, h ((p : ℕ) + q) * x q) * r ^ (p : ℕ) := by
  let : NeZero n := ⟨Nat.ne_of_gt hn⟩
  -- Index the reversed vector by its original coordinate.
  rw [← Equiv.sum_comp Fin.revPerm (fun s : Fin n => c (x s.rev) * r ^ (s : ℕ))]
  simp only [Fin.revPerm_apply, Fin.rev_rev, map_sum, map_mul, Finset.mul_sum, Finset.sum_mul]
  conv_rhs => rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro q _
  -- For fixed q, the polynomial index is p + q modulo n.
  rw [← Equiv.sum_comp (Equiv.addRight q)
    (fun m : Fin n => r * ((c (h m) * r ^ (m : ℕ)) * (c (x q) * r ^ (q.rev : ℕ))))]
  apply Finset.sum_congr rfl
  intro p _
  change r * ((c (h (↑(p + q) : ℕ)) * r ^ (↑(p + q) : ℕ)) *
    (c (x q) * r ^ (q.rev : ℕ))) = (c (h ((p : ℕ) + q)) * c (x q)) * r ^ (p : ℕ)
  have hq := q.isLt
  have hp := p.isLt
  have hshift : r ^ (↑(p + q) + (q.rev : ℕ) + 1) = r ^ (p : ℕ) := by
    rw [Fin.val_add_eq_ite, Fin.val_rev]
    split_ifs with hwrap
    · congr 1
      omega
    · rw [show (p : ℕ) + (q : ℕ) + (n - ((q : ℕ) + 1)) + 1 = (p : ℕ) + n by omega,
        pow_add, hr, mul_one]
  have hcoeff : h (↑(p + q) : ℕ) = h ((p : ℕ) + q) := by
    rw [Fin.val_add_eq_ite]
    split_ifs with hwrap
    · have hbound : (p : ℕ) + (q : ℕ) - n + 2 ≤ n := by omega
      have heq : (p : ℕ) + (q : ℕ) - n + n = (p : ℕ) + q := by omega
      simpa only [heq] using (hper _ hbound).symm
    · rfl
  calc
    _ = (c (h (↑(p + q) : ℕ)) * c (x q)) * r ^ (↑(p + q) + (q.rev : ℕ) + 1) := by
      rw [pow_add, pow_add, pow_one]
      ac_rfl
    _ = _ := by rw [hcoeff, hshift]

/-- T1. Hankel matrix of an (n-1)-almost-periodic sequence is invertible when the
generating polynomial `w = ∑ h_m X^m` is coprime to `X^n - 1`. -/
theorem hankel_det_ne_zero_of_coprime (n : ℕ) (hn : 0 < n) (h : ℕ → ℚ)
    (hper : ∀ m, m + 2 ≤ n → h (m + n) = h m)
    (hcop : IsCoprime (∑ m : Fin n, C (h m) * X ^ (m : ℕ) : ℚ[X]) (X ^ n - 1)) :
    (Matrix.of fun i j : Fin n => h (i + j)).det ≠ 0 := by
  intro hdet
  obtain ⟨x, hx, hk⟩ := Matrix.exists_mulVec_eq_zero_iff.mpr hdet
  let f : ℚ[X] := X ^ n - 1
  let w : ℚ[X] := ∑ m : Fin n, C (h m) * X ^ (m : ℕ)
  let xt : ℚ[X] := ∑ s : Fin n, C (x s.rev) * X ^ (s : ℕ)
  let r := AdjoinRoot.root f
  have hr : r ^ n = 1 := by
    apply sub_eq_zero.mp
    simpa only [f, map_sub, map_pow, map_one, AdjoinRoot.mk_X, r] using (AdjoinRoot.mk_self (f := f))
  have hrows (p : Fin n) : ∑ q : Fin n, h ((p : ℕ) + q) * x q = 0 := by
    simpa only [Matrix.mulVec, dotProduct, Matrix.of_apply, Pi.zero_apply] using congrFun hk p
  have hprod : r * AdjoinRoot.mk f (w * xt) = 0 := by
    simp only [w, xt, map_mul, map_sum, map_pow, AdjoinRoot.mk_C, AdjoinRoot.mk_X]
    rw [hankel_cyclic_sum hn h hper x (AdjoinRoot.of f) r hr]
    simp [hrows]
  have hunit : r ^ (n - 1) * r = 1 := by
    rw [← pow_succ, show n - 1 + 1 = n by omega, hr]
  have hdvd : f ∣ w * xt := AdjoinRoot.mk_eq_zero.mp <| calc
    AdjoinRoot.mk f (w * xt) = (r ^ (n - 1) * r) * AdjoinRoot.mk f (w * xt) := by
      rw [hunit, one_mul]
    _ = 0 := by rw [mul_assoc, hprod, mul_zero]
  have hxt_dvd : f ∣ xt := hcop.symm.dvd_of_dvd_mul_left hdvd
  have hxt_degree : xt.natDegree < n := by
    apply lt_of_le_of_lt (natDegree_sum_le_of_forall_le _ _ (n := n - 1) ?_) (by omega)
    intro s _
    exact (natDegree_C_mul_le _ _).trans ((natDegree_X_pow_le _).trans (by have := s.isLt; omega))
  have hf_degree : f.natDegree = n := by
    simpa only [f, C_1] using (natDegree_X_pow_sub_C (n := n) (1 : ℚ))
  have hxt : xt = 0 := by
    by_contra hne
    have hle := Polynomial.natDegree_le_of_dvd hxt_dvd hne
    omega
  apply hx
  funext q
  have hcoeff : xt.coeff (q.rev : ℕ) = x q := by
    simp only [xt, finsetSum_coeff, coeff_C_mul_X_pow]
    rw [Finset.sum_eq_single q.rev]
    · simp
    · intro s _ hs
      exact ite_eq_right (fun he => hs (Fin.ext he.symm))
    · simp
  rw [hxt, coeff_zero] at hcoeff
  exact hcoeff.symm

end ShallitOP9
