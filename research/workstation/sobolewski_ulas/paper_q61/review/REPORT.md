# Referee report: paper_q61/main.tex (Z_ζ not b-automatic, b not a power of 2)

**Verdict: correct.** No mathematical errors were found. All proofs were checked by hand line by line, and an independent program confirms them numerically and exactly. Only minor presentational fixes are suggested below.

## Run formula and depth convention (vs Schubr, zs.txt Def. 2.2, Thm 3.3)
- Depth: λ_i = #{j : i ≤ j ≤ K, w_i = … = w_j}. It counts toward the most significant end, as in Schubr's definition. So a run at positions p..p+M−1 has depths M..1 from bottom to top, and V_M = Σ_{j<M} ζ^j γ(M−j) is correct.
- γ(λ) = 2^{λ−1}/(ζ^λ − 2^λ) agrees with (3.3). Schubr's U(n,t) = U(bin(n−1)). His E = {0} ∪ {2η}, and ζ ∉ E. His Thm 3.3 gives H(n,ζ)=0 ⇔ U(n−1)=0 for n ≥ 2, and the note's (1) states exactly this. The citations of Thm 5.1, Thm 4.3 and Question 6.1 are accurate.
- The note extends U to words with a leading 0 (needed for C_τ). This is a harmless definitional extension, and the note says so explicitly.

## Proof-by-proof check
- **Lemma concat**: correct. The depth of a position stops at a run boundary, and depths in w are unchanged by appending w'.
- **Lemma V**: correct.
  - γ = −½ − ½(α^λ−1)^{−1} with α = 2/ζ, and ζ^{−m}/(α^m−1) = 1/(2^m−ζ^m).
  - The tail with m = M+k becomes u/(2^k−ζ^k u) with u = ζ^M 2^{−M}.
  - Holomorphy: the bound |2^k−ζ^k u| ≥ 2^k−r gives uniform convergence on |u| ≤ r < 2.
  - ψ_i = q/(1−q) with q = ζ^{i−1}2^{−i}, i.e. ψ_i = (2^iζ^{1−i}−1)^{−1} and ψ_1 = 1. The interchange of sums is justified by Σ_k (|u|2^{−k})/(1−|u|2^{−k}) < ∞.
- **Lemma zero**: correct. There are 2E runs of length L at positions iL, giving a geometric sum in ω = ζ^L ≠ 1 with ω^{2E} = 1. Divisibility: 4^{Lφ(K)} ≡ 1 (mod K), so the sum is ≡ (E/φ(K))·(…) and K | E/φ(K).
- **Lemma prod**: correct.
  - c(X−1) = (c−1)X + (X−2^ℓ) + τ, and the three summands occupy the disjoint bit ranges [L, L+ℓ), [ℓ, L) and [0, ℓ−1). Bit ℓ−1 is 0 because τ < 2^{ℓ−1}, and bit L is 0 because c−1 is even. So there are no carries and β has the stated form and length L+ℓ.
  - β begins and ends with 1. The gaps 0^{L−ℓ} and the bottom block 0^{L+m} meet β at differing letters. The internal factors (…0 | 1… | 0…) also meet at differing letters.
  - The positions (2i+1)L+m for β and (2i+2)L+ℓ+m for the gaps are right.
  - A + B = Σ_{j=1}^{2E−1} ω^j = −1, so the V_{L−ℓ} coefficient is −ζ^{m+ℓ}. κ depends only on L mod d.
  - (Only L ≥ ℓ+1 is actually needed; L ≥ ℓ+2 is harmless.)
- **Lemma nonzero**: correct.
  - For L ≡ L* (mod d), the non-Ψ parts of (V) for M = L+m and M = L−ℓ, and κ, depend only on ζ^L = ω. So h is one fixed function.
  - The Ψ arguments are ωζ^m2^{−m}z and ωζ^{−ℓ}2^ℓz, so h is holomorphic on |z| < 2^{1−ℓ}, which contains 2^{−L} for L ≥ ℓ.
  - h'(0) = ½ωζ^m(2^{−m}−2^ℓ) ≠ 0 since ℓ ≥ 2. Hence h has an isolated zero (or none) at 0, and h(2^{−L}) ≠ 0 for large L.
- **Main proof**: correct.
  - Eilenberg (AS Thm 6.6.2): b-automatic ⇔ the b-kernel is finite. The subsequences (χ(b^k x))_x (r = 0) belong to the kernel, so (ker) holds for some k0 < k1.
  - The passage from Z_ζ to 𝒩 = {n−1 : n ∈ Z_ζ, n ≥ 2} is a shift plus a finite modification, under which automaticity is preserved.
  - Construction: K = o^{k0} and E = dKφ(K) give d | E and Kφ(K) | E, so U(y_{L,E}) = 0 and K | y. 2^L | y and L ≥ sk0 give 2^{sk0} | y. Since gcd(2,K) = 1, x_L is an integer.
  - b^{k0}x_L = y ∈ 𝒩 (y ≥ 1). b^{k1}x_L = 2^{sP}o^P y with c = o^P odd and ≥ 3. Lemma nonzero applies with m = sP and L* = 1 ≢ 0 (d ≥ 2), so χ(b^{k1}x_L) = 0 ≠ 1 = χ(b^{k0}x_L) for large L ≡ 1 (mod d). This contradicts (ker).
  - Hidden requirements (x_L an integer, L ≥ sk0, L ≥ ℓ+2) are all met by taking L large in the class 1 mod d. Nothing is missing.

## Independent computation
Script: `review/ref_check.py` (written from scratch; exact arithmetic in Q(ζ_d) via fmpq_poly mod Φ_d). All checks passed, with 0 failures:
1. Exact integer determinants H(n,−1) for 2 ≤ n ≤ 45 agree with the zero test U(n−1) = 0 (zeros at n = 3, 7, 11, 23, 27, 37, 43).
2. Lemma zero for d = 2..9, E ∈ {d, 2d}, L ≤ 8 with d ∤ L. Divisibility checked for K ∈ {1,3,5,9,15,21,25,27}.
3. Lemma prod: 3360 cases (d ∈ {2,…,7}, c ∈ {3,5,7,9,11,13,15,25,27,45}, E ∈ {d,2d}, 2d values of L ≥ ℓ+2, m ≤ 3). In each case U was computed directly from the binary word of 2^m c y and compared with the closed form. No case had U(2^m c y) = 0.
4. (V) and the ψ_i series to 30 digits for d ∈ {2,3,5,6,8}, M < 20.
5. End-to-end construction for b ∈ {3, 6, 10, 12} with hypothetical (k0,k1) ∈ {(0,1),(1,2),(1,3)}, d ∈ {2,3}: in every case U(b^{k0}x_L) = 0 and U(b^{k1}x_L) ≠ 0.

## Minor points (suggested edits)
1. **Notation clash**: E denotes both Schubr's exceptional set {0} ∪ {2η} (§2 and the Remark) and the repetition count in (1^L0^L)^E. Rename one, e.g. Schubr's set to 𝓔 or the exponent to R.
2. **Second notation clash**: t_{ℓ−2}…t_0 (the digits of τ) collides with t = ζ. Use, e.g., τ_{ℓ−2}…τ_0.
3. **Lemma nonzero**: say explicitly that L ≥ ℓ+2 is assumed, so that Lemma prod applies and V_{L−ℓ} has M ≥ 1. It is currently implicit in "sufficiently large".
4. **Lemma prod**: the hypothesis L ≥ ℓ+2 can be weakened to L ≥ ℓ+1 (gaps of length ≥ 1 suffice). Optional.
5. **Remark**: "a property special to roots of unity" is not proved, since the case V_L = 0 for infinitely many L in an AP is not excluded for other t. Soften to "we expect" or omit.
6. **Shift invariance**: when citing AS for invariance under shift and finite modification, give the precise theorem numbers rather than "Chapters 5 and 6".
7. **REFEREEPLACEHOLDER**: still present in the AI-use section.
