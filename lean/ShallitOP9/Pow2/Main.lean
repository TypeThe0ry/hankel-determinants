import Mathlib
import ShallitOP9
import ShallitOP9.Pow2.Circ
import ShallitOP9.Pow2.Coprime
import ShallitOP9.Pow2.Seq
open Polynomial

namespace ShallitOP9

/-- Generating polynomial of the window `a_{2^j+m}`, `m < 2^j`. -/
noncomputable def wpoly (j : ℕ) : ℚ[X] := ∑ m : Fin (2 ^ j), C ((a (2 ^ j + m) : ℤ) : ℚ) * X ^ (m : ℕ)

theorem wpoly_coprime (j : ℕ) : IsCoprime (wpoly j) (X ^ (2 ^ j) - 1) := by
  apply isCoprime_X_pow_two_pow_sub_one
  · have hev : (wpoly j).eval 1 = ∑ m : Fin (2 ^ j), ((a (2 ^ j + m) : ℤ) : ℚ) := by
      change (evalRingHom (1 : ℚ))
        (∑ m : Fin (2 ^ j), C ((a (2 ^ j + m) : ℤ) : ℚ) * X ^ (m : ℕ)) = _
      rw [map_sum]
      apply Finset.sum_congr rfl
      intro m hm
      simp [evalRingHom]
    apply isCoprime_X_sub_one_of_eval
    rw [hev]
    apply ne_of_gt
    apply Finset.sum_pos
    · intro m hm
      have : (0 : ℚ) < ((a (2 ^ j + m) : ℤ) : ℚ) := by
        simp [a]
        positivity
      exact this
    · exact Finset.univ_nonempty
  · intro L hL
    obtain ⟨m, hm, hdm⟩ := pow2_dm_ne_zero j L hL
    let N : ℕ := 2 ^ L
    let T : ℕ := 2 ^ (j - L)
    let c : ℕ → ℚ := fun r => ((a (2 ^ j + r) : ℤ) : ℚ)
    have hNT : N * T = 2 ^ j := by
      dsimp [N, T]
      rw [← pow_add]
      congr 1
      omega
    have hpoly : wpoly j = ∑ s : Fin (N * T), C (c s) * X ^ (s : ℕ) := by
      change (∑ s : Fin (2 ^ j), C ((a (2 ^ j + s) : ℤ) : ℚ) * X ^ (s : ℕ)) = _
      rw [← hNT]
      congr 1
      funext s
      simp only [c, hNT]
    have hcoeff : (wpoly j %ₘ (X ^ N + 1)).coeff m =
        ∑ t : Fin T, (-1 : ℚ) ^ (t : ℕ) * c (m + N * t) := by
      rw [hpoly]
      exact coeff_modByMonic_alt N T (by dsimp [N]; positivity) c m (by simpa [N] using hm)
    apply isCoprime_of_modByMonic_ne_zero L (wpoly j)
    intro hzero
    have hczero : (wpoly j %ₘ (X ^ N + 1)).coeff m = 0 := by
      rw [show X ^ N + 1 = X ^ (2 ^ L) + 1 by dsimp [N]]
      rw [hzero]
      simp
    rw [hcoeff] at hczero
    have hcast :
        (∑ t : Fin T, ((-1 : ℤ) ^ (t : ℕ) * a (2 ^ j + m + N * t) : ℤ) : ℚ) =
          (∑ t : Fin T, (-1 : ℚ) ^ (t : ℕ) * c (m + N * t)) := by
      apply Finset.sum_congr rfl
      intro t ht
      dsimp [c]
      norm_cast
      congr 2
      simp [N]
      omega
    have hrat : (∑ t : Fin T, ((-1 : ℤ) ^ (t : ℕ) * a (2 ^ j + m + N * t) : ℤ) : ℚ) ≠ 0 := by
      intro hz
      apply hdm
      have hzeroInt : ∑ t : Fin T, (-1 : ℤ) ^ (t : ℕ) * a (2 ^ j + m + N * t) = 0 := by
        exact_mod_cast hz
      convert hzeroInt using 1
    rw [← hcast] at hczero
    exact hrat hczero

theorem hankel_pow2_pow2 (j : ℕ) : (hankel (2 ^ j) (2 ^ j)).det ≠ 0 := by
  let h : ℕ → ℚ := fun m => ((a (2 ^ j + m) : ℤ) : ℚ)
  have hper : ∀ m, m + 2 ≤ 2 ^ j → h (m + 2 ^ j) = h m := by
    intro m hm
    have hm' : m < 2 ^ j := by omega
    have hs := pow2_shift j m hm'
    have hletters : letter (2 ^ j + (m + 2 ^ j)) = letter (2 ^ j + m) := by
      rw [show 2 ^ j + (m + 2 ^ j) = 2 ^ (j + 1) + m by rw [pow_succ]; omega]
      exact hs.symm
    dsimp [h]
    simpa [a] using congrArg (fun x : Fin 4 => (x : ℕ) + 1) hletters
  have hcop : IsCoprime
      (∑ m : Fin (2 ^ j), C (h m) * X ^ (m : ℕ) : ℚ[X]) (X ^ (2 ^ j) - 1) := by
    simpa [h, wpoly] using wpoly_coprime j
  have hdet := hankel_det_ne_zero_of_coprime (2 ^ j) (Nat.two_pow_pos j) h hper hcop
  have hmatrix : (Int.castRingHom ℚ).mapMatrix (hankel (2 ^ j) (2 ^ j)) =
      Matrix.of fun i k : Fin (2 ^ j) => h (i + k) := by
    ext i k
    simp [h, hankel, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
  intro hz
  apply hdet
  have hcast := RingHom.map_det (Int.castRingHom ℚ) (hankel (2 ^ j) (2 ^ j))
  rw [hmatrix] at hcast
  rw [hz] at hcast
  exact hcast.symm

theorem hankel_pow2_pow2_succ (j : ℕ) : (hankel (2 ^ j) (2 ^ j + 1)).det ≠ 0 := by
  let h' : ℕ → ℚ := fun m => ((a (2 ^ j + 1 + m) : ℤ) : ℚ)
  have hn : 0 < 2 ^ j := Nat.two_pow_pos j
  have ha (m : ℕ) (hm : m < 2 ^ j) : a (2 ^ (j + 1) + m) = a (2 ^ j + m) := by
    simp only [a, pow2_shift j m hm]
  have hper : ∀ m, m + 2 ≤ 2 ^ j → h' (m + 2 ^ j) = h' m := by
    intro m hm
    dsimp only [h']
    rw [show 2 ^ j + 1 + (m + 2 ^ j) = 2 ^ (j + 1) + (m + 1) by
      rw [pow_succ]; omega, ha (m + 1) (by omega)]
    rw [show 2 ^ j + (m + 1) = 2 ^ j + 1 + m by omega]
  let h : ℕ → ℚ := fun m => ((a (2 ^ j + m) : ℤ) : ℚ)
  let w' : ℚ[X] := ∑ m : Fin (2 ^ j), C (h' m) * X ^ (m : ℕ)
  have hlast : h' (2 ^ j - 1) = h 0 := by
    dsimp only [h', h]
    rw [show 2 ^ j + 1 + (2 ^ j - 1) = 2 ^ (j + 1) + 0 by
      rw [pow_succ]; omega, ha 0 hn]
  have hrotate : X * w' = wpoly j + C (h 0) * (X ^ (2 ^ j) - 1) := by
    change X * (∑ m : Fin (2 ^ j), C (h' m) * X ^ (m : ℕ)) =
      (∑ m : Fin (2 ^ j), C (h m) * X ^ (m : ℕ)) + C (h 0) * (X ^ (2 ^ j) - 1)
    obtain ⟨k, hk⟩ : ∃ k : ℕ, 2 ^ j = k + 1 := ⟨2 ^ j - 1, by omega⟩
    simp only [hk, Nat.add_sub_cancel] at hlast
    rw [hk, Fin.sum_univ_castSucc, Fin.sum_univ_succ]
    simp only [Fin.val_castSucc, Fin.val_last, Fin.val_succ, Fin.val_zero, pow_zero, mul_one]
    rw [hlast, mul_add, Finset.mul_sum]
    have hshift (m : ℕ) : h' m = h (m + 1) := by
      simp only [h', h, Nat.add_assoc, Nat.add_comm 1 m]
    simp only [hshift, mul_left_comm X, ← pow_succ']
    ring
  have hcop : IsCoprime w' (X ^ (2 ^ j) - 1) := by
    have hprod : IsCoprime (X * w') (X ^ (2 ^ j) - 1) := by
      rw [hrotate]
      exact (wpoly_coprime j).add_mul_right_left (C (h 0))
    exact hprod.of_mul_left_right
  have hdet := hankel_det_ne_zero_of_coprime (2 ^ j) hn h' hper hcop
  have hmatrix : (Int.castRingHom ℚ).mapMatrix (hankel (2 ^ j) (2 ^ j + 1)) =
      Matrix.of fun i k : Fin (2 ^ j) => h' (i + k) := by
    ext i k
    simp [h', hankel, Nat.add_assoc, Nat.add_left_comm, Nat.add_comm]
  intro hz
  apply hdet
  have hcast := RingHom.map_det (Int.castRingHom ℚ) (hankel (2 ^ j) (2 ^ j + 1))
  rw [hmatrix] at hcast
  rw [hz] at hcast
  exact hcast.symm

end ShallitOP9
