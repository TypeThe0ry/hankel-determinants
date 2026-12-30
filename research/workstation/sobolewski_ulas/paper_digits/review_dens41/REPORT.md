# Referee report: Section 10, (b,a)=(4,1) part (Theorem thm:dens41)

Scope: the table, Lemmas orbit41, nondeg41 and window41, eq. (state41), and the proof of Theorem thm:dens41. The section was later retitled and a b-3 subsection added; the (4,1) text I checked is unchanged.

**Verdict:** the theorem and its proof are correct. I found one wrong justification in Lemma orbit41: the conclusion holds, but the stated reason does not. There are also two wrong numerical constants and a few exposition points. None of them affects the result.

## Findings

1. **(minor, wrong justification) Lemma orbit41, exclusion of -2.** The text says that 2 and -2 are "both ≡ 2 (mod 3) with v_3=0". This is false for -2, since -2 ≡ 1 (mod 3). In fact -2 satisfies both invariants: v_2(-2)=1 and -2 ≡ 1 (mod 3). So the invariants do not exclude it. The claim -2 ∉ X is still true:
   - -2 is neither 1 nor -1/3.
   - -2 = x/4 gives x = -8, and v_2(-8) = 3 > 1.
   - -2 = φ(x) gives 3x²+8x-3 = (3x-1)(x+3) = 0. Then x = 1/3 fails the invariant (3x = 1 ≢ 2), and x = -3 has v_3 = 1.

   Fix: replace the sentence with this argument. Note that -2 is only used to exclude -1/2 (through x/4 = -1/2). The remaining exclusions (0, 2, and -1/2 through φ) are correct.
2. **(typo-level) Lemma nondeg41: two constants at q=0.** The text says Ω(Π_0) = 1·1 − 1·0 = 1. But with Ω = d1·t0 − d0·t1 and Π_0 = (1,0,1,1), Ω(Π_0) = 1·0 − 1·1 = −1. As a consequence, C_2(Π_0) = −(2·1+0)(−1) = 2, not −2. The direct determinants confirm this: C = 2, E = −1 at n = 2 with ε' = (−1)^{q+1}. Only "nonzero" is used, so nothing breaks.
3. **(exposition)** The proof of the theorem uses the letter C for the conditional constant in θ = C + ΔY. This clashes with C_ρ; rename it (e.g. c₀).
4. **(exposition)** The conventions g_0(∞) = 0 and φ(∞) = 1 in T_0 are never reached in eq. (state41), because e = 0 with m' = 0 gives n = 1. Only g_2(∞) = 1/2 (n = 2) and φ(∞) = 1 in x_1 are used. This is harmless, but could be said.
5. **(exposition)** The window lemma is applied "one block at a time" while other active blocks vary. This works because the lemma holds for arbitrary m_1 and m_2, including adjacent active blocks. Saying this in one sentence would justify θ = c₀ + ΔY.

## Checked by hand (correct)

- **Table vs id_4_1.log:** δ, τ, C = detZ and E = wadjZw match for all ρ, including the signs (the log's τ for ρ = 1 and ρ = 3 is the same expression as the paper's). The relations det H_n = ε'(C det H_{n0} − E S_{n0}) and S_n = ε' C S_{n0} agree with Proposition prop:H. The initial values (1,0), (1,1) and (det H_1, S_1) = (0,1) are correct.
- **Increments:** −E/C gives g_0 for ρ = 0, 1 and g_2 for ρ = 2, 3. The recursion for x_q follows from δ/τ.
- **Lemma orbit41:** the 2-adic cases v_2 = 1 → −1, 0 → 1, and <0 → 0 are right. The 3-adic computations for x = 1+3s and x = y/3, and division by 4, are right. The exclusions of 0, 2 and −1/2 (via 3x²+4x = 0) are right.
- **Lemma nondeg41:**
  - u/4 = φ(u) ⇔ (u−2)(u²+2u+2) = 0, and φ(u) = −1/3 ⇔ (2u+1)² = 0.
  - The pairs for ρ = 1, 2, 3, 0 have the right indices, including k−1 = 4(q−1)+3, and the q = 0 pairs (1, −1/3) and (−1/3, 2/3) are right.
  - The condition q+1 < k is used correctly, with Π_0 handled separately.
  - τ_k ≠ 0 and C ≠ 0 hold in all cases, so S_n ≠ 0.
- **eq. (state41):** with m = 4m'+e, (ρ,q) = (e+1, m') for e ≤ 2 and (0, m'+1) for e = 3, and n_0 − 1 = m'. The maps T_e and the increments ι_e are correct. The reset gives c* = (−1/3, −10/29).
- **Lemma window41:**
  - Increments: g_0(−1/3) = 9/91, g_2(−1/12) = −1/10, g_2(−1/3) = −1, g_2(−10/29) = −10/9.
  - Sums: −911/910 for e = 0 and −28/9 for e = 1. Difference Δ = 17281/8190, in lowest terms.
  - The intermediate states are as stated, and both words end in c*.
- **Proof of Theorem thm:dens41:**
  - A block is active with probability 2^{−9}; given that, e is uniform.
  - The binomial maximum is ≤ sqrt(2/(πK)) ≤ K^{−1/2}.
  - Chernoff lower tail with δ = 1/2: exp(−μ/8) = exp(−2^{−12}N).
  - If K ≥ 2^{−10}N > 0 then K ≥ 1, and K^{−1/2} ≤ 2^5 N^{−1/2}.
  - The geometric sum gives O(X/√log X).

## Independent computation (verify_dens41.py, log in verify_dens41.log)

- δ_k and τ_k computed directly as exact determinants of D_k, for 1 ≤ k < 240, agree with the table (with ε = +1) and with x_k from the recursion. 0 mismatches.
- det H_n and S_n = det(H+U) − det H computed exactly with flint for n ≤ 300:
  - θ_n equals both the recursion and the digit/state form (state41).
  - The C/E relation holds exactly with ε' = (−1)^{q+1}.
  - The only zero is n = 1.
- Window pairs, using actual determinants modulo 2^61−1 and 10^9+7: (n = 1415, 1431), (2439, 2455), (3463, 3479), i.e. m_1 ∈ {1,2,3} with m_2 empty. In each case θ(e=0) − θ(e=1) = Δ, and det H_n ≡ θ_rec·S_n.
- **Not tested:** a pair with nonempty m_2 using actual determinants (n ≈ 5660 was too costly on the loaded machine). The supplement's check_dens41.py covers this only through the recursion.
- Section 11's range claim checks out: x_q ∈ (−1.8601, 2.5896) for q ≤ 1250, consistent with (−1.87, 2.59).
