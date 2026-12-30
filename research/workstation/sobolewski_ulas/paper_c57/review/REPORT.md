# Referee report: paper_c57/main.tex ("Hankel determinants at twice a root of unity")

## Verdict
**Minor revision.** Theorem 1 holds, and the proof is right in substance. There is one real gap, in the archimedean step for non-principal ζ, and it has a one-line fix. Two attribution statements need to be corrected: the comparison with SU Theorem 5.5, and how much of the run description and of Lemma 9 is already in Schubr. Once these are fixed the note can be submitted.

## Independent computation (review/ref_check.py, log review/ref_check.log)
I wrote this program from scratch; it does not reuse supplement/check_c57.py. All of the following checks pass:
- A_d (built directly from SU's half-open intervals) agrees with the description (i)/(ii) for d=2..5 and n<2^16, and for d=6..8 and n<2^15.
- Exact integer determinants at t=-2 agree with the prediction for 2≤n<110.
- For d=2 the non-vanishing set is {n_k-1, n_k, n_k+1} with n_k=⌈2^{k+2}/3⌉, and also equals the word list `(10)^j(ε|1|11|110|100|1001)`, for n<2^18.
- Determinants mod p, with primes different from the supplement's, **for every element of order d** (that is, every Galois conjugate): d=3, p=3000000019, n<260; d=4, p=3000000037, n<260; d=5, p=3000000151, n<160; d=7, p=3000000109, n<120. There were 0 mismatches either way: no predicted zero is nonzero mod p, and no predicted non-zero is 0 mod p.
- Proposition 6 in the form H = (-1)^n G Σ w_k²/u_k, with G/∏u_k^{E_k} = ±2^a, holds for 80 random n<700 and random weights mod 2^61-1. E_k≥1 holds in every case tested.
- The per-length counts of Corollary 2, F(ℓ)+F(ℓ-d)+Σ_{j<d}F(ℓ-d-j), match brute force for d=2..5 and ℓ≤16.
- A diagnostic (not a pass/fail check) shows that the top-term dominance fails for non-principal ζ; see E1.

## Errors and fixes

**E1 (gap, Z=∅ case).** The text says "its summand has modulus 2^{K-1}/|ζ-1| = 2^{K-1}/(2 sin(π/d))". This equality holds only for ζ = e^{±2πi/d}. For other primitive ζ, |ζ-1| can be as large as 2, and then the top term need not dominate. Example: d=5, ζ=e^{4πi/5}, n=7 (n-1=110). The top term has modulus 1.051, the other terms total 1.114, and the sum is 0.872, which is not zero. Up to n<2^14 there are 68,550 such cases for d=5,7.
*Fix:* insert before the estimate: "Since H(n,t)∈ℤ[t] and all primitive d-th roots of unity are Galois conjugate over ℚ, H(n,2ζ)=0 iff H(n,2e^{2πi/d})=0; so we may assume ζ=e^{2πi/d}, where |ζ-1|=2sin(π/d)." With this assumption the rest of the inequality is correct: the other terms total at most (2^{K-1}-1/2)/(2sin(π/d)), which is less than the top term. The cases |Z|≥1 need no change, because u_k=0 iff d|r_k for every primitive ζ.

**E2 (attribution, after Corollary 2).** The note says "This sharpens the bound O(X^{δ_d}), δ_d<1+log_2(1-2^{-d}), of [SU, Thm 5.5]". This is misleading. In SU's proof, δ_d = log_2 R, where R is the root in (1,2) of x^{d-1}-x^{d-2}-…-1 (their B(x)=(x-1)(x^{d-1}-…-1)). That root is exactly ρ_{d-1}, so δ_d = α_d. SU's statement only records the cruder bound δ_d<1+log_2(1-2^{-d}). For d=2, SU already give N_2(x)≤3log_2 x.
*Fix:* "The upper bounds N_2(X)≤3log_2X and N_d(X)=O(X^{log_2 R}) of [SU, Thm 5.5] have, by their proof, R=ρ_{d-1}. Corollary 2 shows that they are sharp up to a constant; the new content is the matching lower bound, which rests on the non-vanishing part of Theorem 1." Remove the comparison with 0.807.

**E3 (attribution, Schubr).**
1. The run description (i)/(ii) of the zero set is, given that A_d equals the zero set, the complement of Schubr's regular language Σ*1𝒴 ∪ 0𝒴̄ [Sch, Thm 5.3]. The "Equivalently … A_d" statement is therefore an equivalent form of Sch Thm 5.3.
2. The proof of Lemma 9 follows Schubr's proof of Thm 5.3 almost step for step: the same word Y with Y_i=1 iff b_i=b_l, the comparison via Lemma 5.2, and the split into e≥0 and e<0.

Say this explicitly, for example: "Lemma 9 is the direction of [Sch, proof of Thm 5.3] that we need; we include it for completeness." The genuinely new content is the short non-vanishing proof and the lower bound in the count. It is also worth one sentence that Schubr's run formula [Sch, Thm 3.3] excludes exactly t∈E∋2ζ, because G̃ can vanish there, and that the polynomial form with exponents E_k is what handles this case.

**E4 (citation number).** The citation "[Fu, Proposition 4]" should be **Proposition 6**. In paper_short/main.aux, prop:run has number 6, and def:data has number 5.

**E5 (unverified claim).** The abstract says the conjecture "was proved … by a formal proof in Lean". The note also says "We have not read the trureturing proof", and Schubr only says it "was proved in the trureturing repository" (the Lean library he mentions contains the reflection and deletion lemmas). Either verify the claim or write "was proved in the trureturing repository".

## Checked and correct
- **Definition 5:**
  - r_k gives L,…,1 down a run, with r_K=1.
  - Type (a)/(b) matches SU Thm 4.2(a)/(b) via n_k-1 = b_k…b_0, possibly complemented.
  - E_k≥1 holds because 2^k<n_k.
  - c_k is a signed power of 2. The ± is ε=-1 iff n_k∈{2,4}, as in Fu; I suggest stating it.
- **Proposition 6:**
  - The sketch is consistent with Fu's full proof, including (w'_K-2^{r_k-1}w_k)/2^{r_k-2}=u_k.
  - The step from the rational identity to the polynomial identity is valid because every E_k≥1.
- **Specialisation:** u_k = 2(2ζ)^k(ζ^{r_k}-1) is correct, and so is w_k²/u_k = (2ζ)^k/(2(ζ^{r_k}-1)).
- **|Z|≥2 case:** correct.
- **Z={k_0} case:**
  - k_0=0 gives E_0=1.
  - Type (b) with k_0≥1 gives E=2^{k_0}≥2.
  - For type (a), E=1 iff n_{k_0}=2^{k_0}+1 iff b_{k_0-1}=…=b_0≠b_{k_0}.
  - Each run contributes ⌊L/d⌋ positions to Z, and the position with r_k=d is the lowest position of its run iff L=d.
  - Together these give (ii).
- **Lemma 9:**
  - The choice of run in the last sentence covers all cases.
  - Y=0^dT with |T|=p+L-d≥1.
  - κ≥2: Y begins 0^d while z begins 0^{d-1}1, so Y<z.
  - κ=1: |T|=r, and T≠1^r for r<d.
  - The x=1 and x=0 cases (s odd, s≥1) give 2^ls-z≤n≤2^ls+z+1.
  - The leading-zero case gives s=1.
  - The closed intervals [2^ls-z, 2^ls+z+1] contain the same integers as SU's (2^ls-z-1, 2^ls+z+1].
- **d=2 word list:** complete and correct (computationally confirmed against n_k).
- **Corollary 2:**
  - Words correspond to compositions.
  - The counts F(ℓ-d)+Σ_j F(ℓ-d-j) are correct.
  - F≍ρ^ℓ holds because the dominant root is simple and the other roots have modulus less than 1 (SU's cited Lemma 3.6).
  - For d=2 there are 1–3 words per length.
  - α_3=0.6942… is correct.

## Minor points
1. **d=2 sentence.** SU Thm 5.4 proves only the vanishing for n≠n_k-1, n_k, n_k+1; the non-vanishing there is part of Conjecture 5.7. Rephrase as "agrees with A_2 = ℕ⁺∖⋃{n_k-1,n_k,n_k+1} [SU, §5]". Also, "three neighbours of each term" should read "each term and its two neighbours".
2. **Lemma 9 hypothesis.** The current wording parses ambiguously. Suggest: "(a) L>d, or (b) L=d and the positions below R are nonempty and do not form a single run of length <d."
3. **"This answers Problem 6.6".** Schubr already notes that Conjecture 5.7 describes the set asked for in Problem 6.6. Soften to "gives a description of the kind asked for in Problem 6.6, and its exact counting order".
4. **Corollary proof.** Make the ranges explicit: the upper bound sums over ℓ≤⌊log_2(X-1)⌋+1, and the lower bound uses all words of length ⌊log_2 X⌋.
5. **AI section.** The text still contains `REFEREEPLACEHOLDER`, which must be filled in or removed.
6. **Verification section.** If E1 is adopted, mention that the mod-p checks cover all elements of order d.
