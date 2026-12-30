# Referee report: sec8.tex, subsection "The shifts by eight and nine" (lines 121-163)

## Verdict
**Correct.** The case k=8 of Theorem sixseven and Theorem nine (b=3, k=9) are proved, and so is the comparison with Conjecture rule. I found no errors. There are no real gaps, only presentation points (below).

## Hand verification (line by line)
- **Lemma W3 (123-130).** i+j+4 = 3(i'+j'+1)+r+r'+1 is divisible by 3 only when r+r'=2, and then nu_3 equals w(i'+j'+2), the W^(1) entry. So N splits as the {0,2} pair block plus W^(1)_{n1}. The class sizes, det N = ±(D^(1)_q)^3, 1^T N^{-1} 1 = 3 sigma^(1)_q, and the three formulas for D^(3)(c) all check (Lemma rk1, Lemma pair for W^(1)). The bordered determinants check too, with blocks (0,2),(2,0),(1,1) for n = 3q, 3q+1, 3q+2. The zero window [n-1,n+3], the claim S^(3)=0 when D^(3)=0, sigma^(3) and the zero set of G^(3) all check.
- **Lemma red8 (131-138).** The extended difference formula is valid for 1<=x'<=12. The blocks after the row and column operations are H2+2U, U-cW2, U, cW2, 0, -cW3, as stated. The sign and factor in (-c)^{n2}(D3 det M(2) + S3 E / c) come out right from Lemma tools(i). The closed forms come from Kmu(B)/(A) with mu=1, b=3, (H^(1),W,Sigma) -> (H^(3),W^(2),H^(2)), using H2 = H3 - 3U + cW2. This is the same substitution as in red7, so it stays within the hypotheses of Kmu (a generic polynomial identity). P^(3,2) = P^(3) holds.
- **Line 139.** The three formulas for det H^(8) at 3p, 3q+2, 3q+1 follow, with class sizes (p,p,p), (q+1,q+1,q), (q+1,q,q) and x = 2 + sigma^(3)_q / 2.
- **The "word for word" claim (141-145).** I redid the derivations for general mu. It holds:
  - q=3u+1: the fraction is (2mu - K')/2, so P/Phi = theta3_{3u+1} + x + 2mu - 3 - mu^2/2 + mu - K'/2.
  - q=3u+2: the fraction is mu - K''/2.
  - q=3u, u in D, u>=1: P/Phi = lambda + theta3_{q+1} + (beta3 - (mu^2/2) Delta3 - mu w3/delta3)/(r3+1), with lambda = x + 2mu - 3 - (mu^2/2) sigma2_q. Substituting as in q70 gives exactly F_mu = (mu^2/2)(r+1) - mu w/delta - L w^2/(2 Delta delta^2). In particular, mu^2/(2L) - mu^2 Delta/(2LE) = mu^2(r+1)/(2E).
  - The sign argument for F_mu/E > 0 holds for every mu > 0.
  - Cases (i)-(iii) do not depend on mu. In (i) the x- and sigma2-terms form a multiple of Phi because sigma2_q = sigma2_{q+1}. In (ii) and (iii) the G2 term vanishes.
  - Both mu=1 positivity statements in line 145 hold for x >= 2.
- **Proof for k=8 (147-149).** I listed every element of D in [n-2, n+8] for each residue of n. The resulting sets of p, q, u are exactly as stated. In every case D3 and D2 are nonzero (W3 window, Wt window) and lambda >= 1/2. The T3=0 fallback via Theorem threethm has the right window. The u-classes for q = 3u, 3u+1, 3u+2 are correct, and u=0 is handled (det H8_1 = 4). The reduction (line 12) is valid for k=8 < 9.
- **Theorem nine (152-163).** The j=3 version of Lemma tri is valid: the shift 9 gives s3(3(y+3)+r+r') and the carry term w(y+4) is the W^(3) entry. The rho in {0,1} and rho=2 analyses are correct and give an "iff" directly.
- **Comparison with Conjecture rule (162).** This is a genuine proof:
  - The direction via zerohalf is fine.
  - (1) With rho+1 >= 3^{l'-1}+2 and rho+3 <= 3^{l'}-3^{l'-1}-1, both 3rho+rho' and 3rho+9+rho' lie in [3^{l'}+2, 3^{l'+1}-3^{l'}-2].
  - (2) n ≡ 5 (mod 9), and G_2 = 5 mod 9.
  - (3) q mod 3^l lies in [3^{l-1}, 2·3^{l-1}-2], so 9(q mod 3^l)+eps and 9(q mod 3^l)+9+eps lie in [3^{l+1}+2, 2·3^{l+1}-1], the G_{l+2} interval. Also q mod 3^l + 1 < 3^l, so there is no wrap-around.
  - Cases (1)-(3) exhaust the complement: rho=2 outside the set means p ≡ 1 (mod 3), or p = 3q or 3q+2 with q and q+1 not in D.

## Errors
None.

## Gaps (all minor; suggested wording)
1. **Line 141, "word for word".** The reader has to redo the general-mu algebra. Suggest adding: "For q=3u+1 the last fraction in the proof of Proposition q71 becomes (2mu-K')/2, and for q=3u+2 it becomes mu-K''/2. For q=3u the formula of the proof of Proposition q70 becomes P^{(3,mu)}_q/Phi^{(3)}_q = lambda + theta^{(3)}_{q+1} + (beta_3 - (mu^2/2) Delta_3 - mu w_3/delta_3)/(r_3+1), with lambda = x + 2mu - 3 - (mu^2/2) sigma^{(2)}_q."
2. **Line 162 (1).** Lemma intervals states only that some l exists. The "same quotient" comes from its proof. Write "by the proof of Lemma intervals".

## Minor points
- **Line 48** states nonvanishing of T3 and positivity of theta3 only for u >= 1. Yet T3_1 is used: k=8 at n=2 (q=0, h3_1, T3_1) and k=9 at n=2 (p=0). From (t3), T3_1 = T_1 = 1 and theta3_1 = 1, so nothing breaks. Suggest "u >= 0" for T3_{3u+1}, or a parenthetical.
- **Line 126.** "G^{(3)}_n ≠ 0 iff n=3q or n=3q+2 with q ∈ D∪(D-1)" can be misread. Suggest "iff n ∈ {3q, 3q+2} for some q ∈ D∪(D-1)".
- **Line 129 (n=3q+1).** Block (2,0) also has one more column than rows. The conclusion stands (it follows from the argument of Lemma G1), but "the blocks (0,2) and (1,1) have one more row than columns and (2,0) one fewer" would be more accurate.
- **Notation.** E is the scalar ê^T adj(M) ê in red8 but Delta+(r+1)L in line 144 (and in q70), and E is also a matrix in Lemma tri. Consider renaming one of them.
- **Line 156.** Lemma tri is stated for j ∈ {1,2}. The extension is justified in the text, but the role of W^(3) and G^(3) in (b) could be named explicitly. Optional.

## Verified by computation (own scripts; python-flint, exact integers and rationals)
Scripts are in `/data/projects/math/sobolewski_ulas/k8b3/review/`:
- `common.py`: definitions of s_3, nu_3, w, D, G_l, H^(k), W^(t), det, 1^T adj 1, and bordered determinants.
- `check_sets.py 750`: for 1 <= n <= 750, det H^(8)_n ≠ 0 matches the window [n-2,n+8] and Conjecture rule. det H^(9)_n ≠ 0 matches the set of Theorem nine and Conjecture rule. 0 mismatches. The listed k=8 orders 0..28, 46.. are confirmed.
- `check_lemmas.py 180 57`, 0 failures:
  - Lemma W3: D3(c) with the same sign for both coefficients, G3, the zero sets, S3=0, sigma3, for n <= 180.
  - Lemma red8: the main identity is exact, including sign. det M(x) and E are exact, including sign, in both class-size cases, for n <= 180.
  - The H8_{3q+1} formula.
  - The closed forms of line 142/144 for mu=1,2, exact at several x, for all u <= 57 in D ∪ (D-1) (resp. D). This includes w >= 0, F_mu/E > 0, Phi ≠ 0, and the mu=1 forms of line 145.
  - Cases (i)-(iii): Phi3=0 and P^(3,1) ≠ 0 for u <= 57.
  - Lemma tri for j=3: det H^(9) formulas for n <= 182.
- `check_comb.py`, for n < 3·10^5, 0 mismatches:
  - Theorem nine's set equals the complement of {n : n, n+9 ∈ G_l}.
  - The k=8 window equals Conjecture rule.
  - The case lists in the k=8 proof cover every needed order.

I did not read or run the author's supplement.
