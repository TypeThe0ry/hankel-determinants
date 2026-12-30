import Mathlib
open Polynomial

namespace ShallitOP9

/-- T2a. -/
theorem isCoprime_X_sub_one_of_eval (w : ℚ[X]) (h : w.eval 1 ≠ 0) : IsCoprime w (X - 1) := by
  have hirr : Irreducible (X - (1 : ℚ[X])) := by
    simpa using irreducible_X_sub_C (1 : ℚ)
  apply IsCoprime.symm
  refine hirr.coprime_iff_not_dvd.mpr ?_
  intro hd
  exact h (dvd_iff_isRoot.mp (by simpa using hd))

/-- T2b. `X^(2^j) - 1 = (X-1) ∏_{L<j} (X^(2^L)+1)`. -/
theorem isCoprime_X_pow_two_pow_sub_one (j : ℕ) (w : ℚ[X]) (h0 : IsCoprime w (X - 1))
    (hL : ∀ L < j, IsCoprime w (X ^ (2 ^ L) + 1)) : IsCoprime w (X ^ (2 ^ j) - 1) := by
  induction j with
  | zero => simpa using h0
  | succ j ih =>
    have hfactor : (X : ℚ[X]) ^ (2 ^ (j + 1)) - 1 =
        (X ^ (2 ^ j) - 1) * (X ^ (2 ^ j) + 1) := by
      rw [pow_succ (2 : ℕ), pow_mul]
      ring
    rw [hfactor]
    exact (ih (fun L hLj => hL L (Nat.lt_succ_of_lt hLj))).mul_right
      (hL j (Nat.lt_succ_self j))

/-- T2c. `X^(2^L)+1` is irreducible over ℚ (Φ_{2^(L+1)}), so a nonzero remainder gives coprimality. -/
theorem isCoprime_of_modByMonic_ne_zero (L : ℕ) (w : ℚ[X])
    (hw : w %ₘ (X ^ (2 ^ L) + 1) ≠ 0) : IsCoprime w (X ^ (2 ^ L) + 1) := by
  have hcyclo : cyclotomic (2 ^ (L + 1)) ℚ = X ^ (2 ^ L) + 1 := by
    rw [cyclotomic_prime_pow_eq_geom_sum Nat.prime_two]
    simp [Finset.sum_range_succ, add_comm]
  have hirr : Irreducible (X ^ (2 ^ L) + 1 : ℚ[X]) :=
    hcyclo ▸ cyclotomic.irreducible_rat (Nat.two_pow_pos (L + 1))
  have hmonic : Monic (X ^ (2 ^ L) + 1 : ℚ[X]) := by
    simpa using monic_X_pow_add_C (1 : ℚ) (Nat.ne_of_gt (Nat.two_pow_pos L))
  exact (hirr.coprime_iff_not_dvd.mpr
    (fun hd => hw ((modByMonic_eq_zero_iff_dvd hmonic).mpr hd))).symm

/-- Shifting a monomial by one block of length `N` negates its remainder. -/
private theorem modByMonic_C_mul_X_pow_block {N r : ℕ} (hN : 0 < N) (hr : r < N)
    (a : ℚ) (t : ℕ) :
    (C a * X ^ (r + N * t)) %ₘ (X ^ N + 1) = C ((-1 : ℚ) ^ t * a) * X ^ r := by
  have hmonic : Monic (X ^ N + 1 : ℚ[X]) := by
    simpa using monic_X_pow_add_C (1 : ℚ) (Nat.ne_of_gt hN)
  induction t with
  | zero =>
    simp only [mul_zero, add_zero, pow_zero, one_mul]
    apply (modByMonic_eq_self_iff hmonic).mpr
    have hdeg : degree (X ^ N + 1 : ℚ[X]) = N := by
      simpa using degree_X_pow_add_C hN (1 : ℚ)
    rw [hdeg]
    exact (degree_C_mul_X_pow_le r a).trans_lt (by exact_mod_cast hr)
  | succ t ih =>
    have hstep : (C a * X ^ (r + N * (t + 1))) %ₘ (X ^ N + 1) =
        (-(C a * X ^ (r + N * t))) %ₘ (X ^ N + 1) := by
      apply modByMonic_eq_of_dvd_sub hmonic
      refine ⟨C a * X ^ (r + N * t), ?_⟩
      rw [Nat.mul_succ, ← Nat.add_assoc, pow_add]
      ring
    rw [hstep, neg_modByMonic, ih, pow_succ]
    simp

/-- T2d. Coefficients of the remainder mod `X^N + 1` are alternating sums. -/
theorem coeff_modByMonic_alt (N T : ℕ) (hN : 0 < N) (c : ℕ → ℚ) (m : ℕ) (hm : m < N) :
    ((∑ s : Fin (N * T), C (c s) * X ^ (s : ℕ) : ℚ[X]) %ₘ (X ^ N + 1)).coeff m
      = ∑ t : Fin T, (-1 : ℚ) ^ (t : ℕ) * c (m + N * t) := by
  classical
  have hsum : (∑ s : Fin (N * T), C (c s) * X ^ (s : ℕ) : ℚ[X]) =
      ∑ t : Fin T, ∑ r : Fin N, C (c ((r : ℕ) + N * t)) * X ^ ((r : ℕ) + N * t) := by
    rw [Nat.mul_comm N T]
    rw [← (finProdFinEquiv : Fin T × Fin N ≃ Fin (T * N)).sum_comp
      (fun s : Fin (T * N) => C (c s) * X ^ (s : ℕ))]
    exact Fintype.sum_prod_type _
  let remCoeff : ℚ[X] →ₗ[ℚ] ℚ := (lcoeff ℚ m).comp (modByMonicHom (X ^ N + 1))
  rw [hsum]
  change (remCoeff (∑ t : Fin T, ∑ r : Fin N,
    C (c ((r : ℕ) + N * t)) * X ^ ((r : ℕ) + N * t))) = _
  simp only [map_sum]
  refine Finset.sum_congr rfl fun t _ => ?_
  have hterm (r : Fin N) :
      remCoeff (C (c ((r : ℕ) + N * t)) * X ^ ((r : ℕ) + N * t)) =
        if m = (r : ℕ) then (-1 : ℚ) ^ (t : ℕ) * c ((r : ℕ) + N * t) else 0 := by
    change ((C (c ((r : ℕ) + N * t)) * X ^ ((r : ℕ) + N * t)) %ₘ
      (X ^ N + 1)).coeff m = _
    rw [modByMonic_C_mul_X_pow_block hN r.isLt, coeff_C_mul_X_pow]
  simp_rw [hterm]
  rw [Finset.sum_eq_single (⟨m, hm⟩ : Fin N)]
  · simp
  · intro r _ hr
    exact ite_eq_right (fun h => hr (Fin.ext h.symm))
  · simp

end ShallitOP9
