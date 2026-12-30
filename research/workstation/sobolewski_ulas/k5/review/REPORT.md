# Referee report: Section 9 ("The Hankel determinants of s_b(m+5) for b>=5"), note3/sec5.tex

**Verdict.** I found no false mathematical statement in Theorem 9.1 (fivethm), Corollary fivecor, Lemmas mult5, neigh5, hard5, hat5, Propositions msign5 and chihat5, or the proof of Theorem fivethm. Every step checks out by hand. There is one false formula, but it sits in a parenthetical remark and does not affect the argument (E1). There is one small gap in a list of excluded digits (G1). The rest are citation and wording points.

## How I checked

- **Hand check, all of Section 9.** I re-derived every step and checked each cited earlier result: its hypotheses, its range of q, its signs, and its q=0 cases.
- **Symbolic check** (`k5/review/sym_mN5b.py`, SymPy):
  - I expanded (mN5) with the entries of (QM), using εk₁t=−λ and εt²=−λ²/δ. The result agrees exactly with (mN5b): the difference is 0.
  - The κ⁴ and κ³ terms do cancel, as the text says.
  - The q=0 value (1/c)(b/2−6/c) is correct.
  - The parenthetical value of m̄_M is wrong; see E1.
- **Exact computations** (`k5/review/rev5.py`, python-flint, exact rationals). I wrote this independently of check_shift5.py.
  - Bases b=5, 6, 7, 8, 9, 10, 11, 12, 13.
  - Theorem fivethm, its sign rule and Conjecture `rule` for k=5:
    - n ≤ 250 for b=5, n ≤ 220 for b=6, n ≤ 120–175 for the other bases.
  - Coranks for n ≤ 80.
  - At all orders N ≤ 150–305, the following:
    - (jac5);
    - Lemma mult5, including both explicit vectors;
    - the decomposition (QM): rank one, third coordinate equal to κ times the first, the value of t² against both closed formulas for t, and t ≠ 0;
    - the signs of h_{N+1}/h_N and h_N/h_{N−1}, and m̄_M = εφ̄_N κ²t² < 0;
    - in Lemma hard5: φ̄_N=0, ψ̄_N=−a, ψ̄'_N=a, formula (mN5b), L ≥ c, (need5), m̄_N > 0, and the q=0 value;
    - Proposition msign5 at every N ∈ 𝓔, N ≥ 3;
    - Lemma hat5(b), (c), (d), Proposition chihat5, and the identity χ̂_n = det H^(5)_{n−1}/det H^(3)_n.
  - (need5) is checked in cases where υ_q > 0: q=20 and 24 for b=5, q=30 for b=6, and q=42 for b=7 (N up to 299).
- **The θ_M formula** (`k5/review/tset5.py`). This is the formula derived in the proof of (need5) from the proof of Proposition Tset:
  θ_M = τ + θ_{q+1} + (θ_q−θ_{q+1})/(1+r_q) + c(1+2υ_q)α_q/a_q.
  - I checked it exactly for (b,q) = (5,4), (5,20), (5,24), (6,5), (6,30), (6,35), (7,6), (7,42), (10,9), (12,11), with both ρ=1 and ρ=b−1.
  - In the same runs I checked:
    - r_q = −α_{q+1}/α_q;
    - Δ_q/(1+r_q) = −α_q/a_q;
    - Lemma mu3;
    - τ > 6/5 (case ρ=b−1);
    - the third term is ≥ 0.

**Results.** No failures. Logs: `k5/review/run1.log`, `k5/review/run2.log`.

(need5) holds with a lot of room: a/λ ≥ 4.8 in every computed case, against the 2/3 needed.

---

## (1) Errors (false statements)

**E1. Lemma hard5, parenthetical after (mN5b).**
- The text says m̄_M = −κ²λ²(P+δ)/(Pδ).
- The correct value is **m̄_M = −κ²λ²(P+δ)/δ**:
  - from the entries: χ̄χ̄' − ι̅² = κ²P(κ²P−2κλ−λ²/δ) − (κ²P−κλ)² = −κ²λ²(P/δ+1);
  - the same value follows from Lemma neigh5: m̄_M = εφ̄_{N'}κ²t², with φ̄_{N'} = P+δ and εt² = −λ²/δ.
- Formula (mN5b) itself is correct; I verified it symbolically with the corrected m̄_M.
- **Fix:** delete the factor P from the denominator.

No other false statement was found.

## (2) Gaps (missing justification)

**G1. Proof of Proposition chihat5, the claim "n'+1 ∉ 𝒟∪(𝒟+1)".**
- The reason given in the text is "the last digits 1, 2, b−2 do not occur in 𝒟".
- In the fourth case, n'+1 = bq+b−2 ∉ 𝒟+1 needs that bq+b−3 ∉ 𝒟. That is the last digit **b−3**, which is not in the list.
- It is true, because 2 ≤ b−3 ≤ b−2 for b ≥ 5 (indeed b ≥ 6 in this case).
- **Fix:** write "the last digits 1, 2, b−3, b−2 do not occur in 𝒟 (as b ≥ 5)".

**G2 (minor). Lemma neigh5, "The signs", the case N−1 ∈ 𝒟.**
- For q=1 we have N=b and d=N−1=b−1.
- Case 2 of the proof of Theorem chi3 is stated only for n = bq+b−1 with q ≥ 1, that is, d ≥ 2b−1. The order b−1 falls under Case 1 there, which does not discuss the ratio h_b/h_{b−1}.
- The argument of Case 2 does apply to d=b−1:
  - h_{d+1}/h_d = (θ_{d+1}/θ_d)·c·δ_d·r_d;
  - r_{b−1} = −1/(b+1) < 0 is the base case of Proposition inv;
  - δ_{b−1} < 0 by Lemma valsign.
- The text's wording "by the same argument" just covers this, but it is better to say so.
- I checked numerically that h_b/h_{b−1} > 0 for b=5,…,13.
- **Fix:** "… and s'>0 by the argument of Case 2 of the proof of Theorem chi3, which applies to every d∈𝒟, d≥1 (for d=b−1 use r_{b−1}=−1/(b+1) from the proof of Proposition inv)."

No other gaps. Points I checked carefully and found sound:
- **Lemma mult5:** the indices i' < q are justified, and the first two entries of x and x' vanish.
- **Lemma neigh5:**
  - the values of x^T m and x'^T m;
  - the identification of the bordered determinant with ±det W^(1)_q, which is nonzero by Theorem shiftW since q ∈ 𝒟∪(𝒟+1) ⊂ 𝒟∪(𝒟−1)∪(𝒟+1);
  - the cofactor ±det W^(1)_{q−1}, which is nonzero since q−1 ∈ (𝒟−1)∪𝒟; for q=1 it is the empty determinant;
  - the 2×2 minor formula.
- **Lemma hard5:**
  - the application of Lemma border2: the smaller order is ≥ 3;
  - L ≥ c ≥ 4, which gives L/(2(L−1)) ≤ 2/3 and (2/3)L > 2;
  - the deduction of positivity from (need5);
  - the identification of every term of θ_M with the proof of Proposition Tset, including Δ_q/(1+r_q) = −α_q/a_q from the proof of Lemma mu3, 2ω_q/(δ_qT_q²) = 2cυ_qΔ_q, and τ ≥ (b−2)c/(2b) ≥ 6/5 by (sigval);
  - the q=0 values φ̄_{b−1} = φ̄_b = 2/b, k₁=0, εt² = −1/c.
- **Lemma hat5(d):** the residue bookkeeping (i' ≤ m−2 because b−3 ≥ 2; i' < q in the third construction).
- **The four-way case split** in the proof of Theorem fivethm: the exclusions b ≥ 6, and q ≥ 1 where needed.

## (3) Wrong or imprecise citations

**C1. Lemma mult5, proof:** "As in the proof of Lemma easy4, bq or bq−1 lies in 𝒟".
- Lemma easy4 argues in the other direction, from bq ∈ 𝒩 to q ∈ 𝒟∪(𝒟+1).
- Here it is immediate: q∈𝒟 gives bq∈𝒟, and q−1∈𝒟 gives bq−1 = b(q−1)+b−1 ∈ 𝒟.
- **Fix:** state this directly.

**C2. Lemma neigh5, the case N−1 ∈ 𝒟 with q=1.** See G2. Case 2 of Theorem chi3 does not literally cover d=b−1; cite the argument instead.

**C3. Lemma hat5(b), proof:** "the computation in the proof of Lemma tilde(b), with H^(1)_{n+1} in the place of H_{n+1} and (jac5) in the place of (jac4)".
- The computation also uses χ̄_{n+1} = det H^(3)_n / h_{n+1}, from the definition at the start of Section 7, in place of (chi).
- **Fix:** add this to the substitution list.

**C4. Lemma hard5, the q=0 case:** "P = 1/θ_{b−1} = 2/b … (Proposition Tset and Proposition rec(0))".
- The value θ_{b−1} = t₁ = b/2 is computed inside the *proof* of Proposition Tset.
- **Fix:** "the proof of Proposition Tset".

All other citations are correct and give exactly what is used, with the right hypotheses, signs and ranges:
- Theorem shiftW, threethm and chi3 (sign; the fact that bq' ∈ 𝓔 lies in 𝒟∪(𝒟+1));
- Lemma border, border2, mult, spread(b),(c), mu3, Wgram(v), valsign;
- Propositions inv, Tset, rec(0), two (with k=5: the zero range d+3 ≤ n ≤ e−6 and the nonvanishing at d+2 and e−5 when e−d ≥ 7);
- Lemma intervals, Theorem zerohalf, Conjecture rule, and [F2, Lemma 2.3].

## (4) Wording suggestions

**W1. Notation clashes in Section 9.**
- **G_N.** G_N = (H^(1)_N)^{-1} clashes with G_n = det[W_{(n+1)×n} | 𝟏] of Sections 3 and 5. g_q = G_q/D_q from the latter even appears in the proof of (need5). Suggest a different letter, e.g. J_N, or just (H^(1)_N)^{-1}.
- **k₁.** In the proof of Lemma neigh5, "k₀, k₁ are the first two entries of k" clashes with the scalar k₁ of (QM). The sentence "which is (QM) … with k₁ replaced by k^T𝟏" is then confusing. Suggest writing the entries of k as k_{(0)}, k_{(1)}, or naming the scalar in (QM) differently (e.g. κ₀ or ℓ).
- **δ and Δ.** In Lemma hard5 they denote −Δ and P−φ̄_{N'}, while δ_q, Δ_q of Section 5 appear a few lines later in the same proof. Also, t and τ are used both in (QM) and in the Tset formula (where t = t_q is a parameter). Suggest renaming, e.g. δ → d₀ and Δ → −d₀.

**W2. Lemma neigh5, statement:** "there are a sign ε and real numbers k₁, t". ε is not ±1; it is 1/s or −1/s'. Write "a real number ε ≠ 0".

**W3. Lemma hard5:** "Now let |M−N|=1, and apply …". |M−N|=1 always holds. Write "Since |M−N|=1, we apply …".

**W4. Lemma hard5, the case q ≥ 1.**
- The case heading covers both alternatives of the lemma with q ≥ 1. The q=0 case occurs only for the second alternative.
- One sentence saying so would help.
- (need5) holds with a large margin (computed a/λ ≥ 4.8); the stated bounds are fine.

**W5. Lemma mult5, last line of the proof.** "then χ̄_N = ι̅_N = κψ̄_N": say "multiplying by e₀^T".

**W6. Introduction (l. 100) and abstract.**
- "singular matrices occur at orders next to/adjacent to elements of 𝒟, namely at n=bq−2 with bq or bq−1 in 𝒟". When bq ∈ 𝒟 the order n is at distance 2 from 𝒟.
- Suggest: "at orders n with an element of 𝒟 among n,…,n+3", or "within distance two of 𝒟".

**W7. Statements elsewhere that are now outdated** (outside Section 9, but affected by it):
- **Abstract:** "our results concern the unweighted sum of digits in base b≥3 and the shifts by one, two, three and four, and they give the vanishing pattern and the coranks" should also mention the shift by five (b ≥ 5).
- **Line 106:** "this is true for k≤4"; could add "and for k=5, b≥5 (Corollary fivecor)".
- **"Use of AI tools":** this section says Theorem zerohalf "was found last". It does not mention how Section 9 was produced and reviewed. Update it if the note's disclosure is meant to be complete.

**W8. Theorem fivethm.** The condition "b divides n+2 and one of n,…,n+3 lies in 𝒟" could also be written "n+2 = bq with bq ∈ 𝒟 or bq−1 ∈ 𝒟", as the Corollary's proof shows. This is optional.

## Files
- `/data/projects/math/sobolewski_ulas/k5/review/sym_mN5b.py`: symbolic check of (mN5b), m̄_M and the q=0 value.
- `/data/projects/math/sobolewski_ulas/k5/review/rev5.py`: exact checks, run as `python rev5.py b NT NM`.
- `/data/projects/math/sobolewski_ulas/k5/review/tset5.py`: the θ_M formula, Lemma mu3, r_q and Δ_q/(1+r_q).
- `/data/projects/math/sobolewski_ulas/k5/review/run1.log` (b=5, 6, 8, 10, 11, 12, 13) and `run2.log` (b=7 up to N=305, b=9): all checks passed.
