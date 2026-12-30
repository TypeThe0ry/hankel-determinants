# Referee report: "How often do binary-digit Hankel determinants vanish at a root of unity?"

Version reviewed: main.tex as of 24 Dec 2026, ~16:20. This includes the extension adding orders 3/4/6 (cntz.c, z{3,4,6}_30.txt).
All scripts and outputs are in this directory. main.tex and supplement/ were not modified.

## Verdict

The mathematics is correct. I checked every proof by hand and found no gap in Theorem 1 (upper bound), Lemma monoid or the first part of Theorem 2. The computations reproduce independently.

One real error needs fixing: **three of the four computer-assisted exponents are rounded up, so the stated bounds are false as written.** The cause is that alpha.py prints `-log2(x0)` with `%.4f`, which rounds instead of truncating.

| d | x0 (recomputed) | -log2 x0 (recomputed) | paper states | correct to state |
|---|---|---|---|---|
| 2 | 0.556412176… | **0.845774…** | 0.8458 (text: "0.84584…") | 0.8457 |
| 3 | 0.615729946… | 0.699630… | 0.6996 | 0.6996 (OK) |
| 4 | 0.605374965… | **0.724099…** | 0.7241 | 0.7240 |
| 6 | 0.612140654… | **0.708065…** | 0.7081 | 0.7080 |

The x0 values in the paper (0.55641, 0.61573, 0.60537, 0.61214) are correct. Only the exponents are wrong. The text value "0.84584…" is a plain arithmetic slip: −log2(0.556412) = 0.845774. Places to fix: Theorem 2, the sentence after Theorem 2 ("α<0.8458"), and the proof of Theorem 2 part 2. The abstract's "0.845" and "0.69" are fine.

## Severity list

1. **Moderate (must fix).** Wrong exponents in Theorem 2, described above. The fix is mechanical: 0.8457, 0.6996, 0.7240, 0.7080. alpha.py should print floor(−log2(hi)·10⁴)/10⁴, or the paper should quote more digits.
2. **Minor (prior art and framing).** The introduction says "the constructions of [SU, Sch] give ≫ log X elements". But Schubr's Theorem 4.3, applied to every composition c with d∤|c|, already gives the X^{1/d} bound in one line. The paper's own proof says "(this is [Sch, Theorem 4.3])". So the first part of Theorem 2 is an immediate corollary of Sch Thm 4.3, and the introduction should say so rather than suggest the prior bound was only log X. (Schubr's Corollary 4.4 states ⌊log2 X/|c|⌋ for a single c, which is probably where "log X" came from.)
3. **Minor (convention).** The paper reads compositions from the least significant end. Schubr reads them from the most significant end (his Def. 2.2). The paper's concatenation cc' puts c at the bottom, while Schubr's U(xy) = t^m U(x) + U(y*) puts x on top. Both are consistent, but the reversal should be flagged explicitly where Sch Lemma 4.1 and Thm 4.3 are cited. Also, "|c| = K+1 its size" is used before the symbol c is introduced.
4. **Minor (rigor remark for cnt.c/cntz.c).** The argument tacitly needs each prime p_j (or ideal p_j) to be coprime to the denominators 2^λ ± 1 (or ζ^λ − 2^λ), so that the computed residue is zero iff p_j | D·U_c. This holds: p_j ≈ 2^61 exceeds 2^34+1, and for φ=2, L=30, it exceeds |N(ζ^λ−2^λ)| ≤ (2^30+1)². cntz.c also checks den ≠ 0. One sentence should say this.
5. **Minor (citation).** SU "Section 5, question (2)" is the infinitude question ("if H(n,t0)=0 for one n≥2, infinitely many?"), not a question about structure. The structure/automaticity question is SU Problem 6.1 (as cited by Schubr). Please adjust "asked about the structure and size … questions (2) and (3)".
6. **Cosmetic.** Some statements are weaker than the proofs give:
   - μ_i ≥ B/2 − 2^{−r−1}, not just B/2 − 1.
   - B ≥ M^{1/4}/(4 log2²M), not just /16.
   - |γ_{−1}| ≤ 2/3, not just 1.

   These are fine as stated. In the supplement:
   - chkub.py contains a confused comment ("degree-1? no: …").
   - c30.txt is redundant with c34.txt.
   - The sentence "for d=2 the two programs agree for M ≤ 20" should name the second program (cnt.py, exact rationals).
7. **Remark (not an error).** Theorem 1 is purely asymptotic. Proposition anti needs B > 6, so r1 ≥ 7 for ζ = −1. At that size the bound is (4/(B−2))^{s/2} ≈ 1, so X_0 is astronomically large. This could be said in one line next to Remark heur, since the data (z_M ≈ 3.5·2^M/M²) would otherwise contradict the theorem. Remark heur is clearly marked as heuristic, which is fine.

## Hand check of the proofs

**Run formula and eq. (runs).** In run k (positions q_{k−1}…q_k−1), position i has depth q_k − i. Substituting λ = q_k − i gives t^{q_{k−1}} Σ_λ t^{r_k−λ} γ(λ) = t^{q_{k−1}} V_{r_k}. Correct. Concatenation (eq. concat) follows. I checked both exactly in Q(ζ) for d = 2,3,4,6 against the digit/depth definition (mech.py).

**Lemma swap.** c contributes ζ^q V_1 + ζ^{q+1} V_r, and c̃ contributes ζ^q V_r + ζ^{q+r} V_1. The difference is ζ^q((1−ζ)V_r − (1−ζ^r)V_1) = −ζ^q a_r. Correct, and verified exactly on random cases.

**Lemma prim.**
- (a) r | N(p)−1 gives N(p) > r > d^φ ≥ N(p) for any p | d, a contradiction. Also 1−ζ | d because ∏_{j=1}^{d−1}(1−ζ^j) = d.
- (b) Conjugates of α have modulus 2, so |N(Φ_r(α))| ≥ ((2^r−1)/3)^φ. Primes dividing Φ_r(α) avoid 2. The order of α modulo such a prime is r or 1. Order 1 forces p | r. Since r ∤ d, r is unramified. LTE applies (e = 1 < r−1) and gives v_p(Φ_r(α)) = 1, so the non-primitive part J is squarefree over r and N(J) ≤ r^φ. r-primitive primes have v_p(α−1) = 0, so I_r' = I_r. Correct. (r-primitive primes cannot lie over r, because N(p) ≡ 1 mod r.)
- (c) Holds by definition.
- (d) Follows from the norm.
- Numerically for ζ = −1, r ≤ 23: the primitive part of 2^r+1 is ≥ (2^r−1)/(3r) and divides the denominator of a_r.

**Lemma indep.** For an r_j-primitive p:
- γ(λ) is p-integral for λ < r_j, by (c) and because the numerator is integral.
- γ(r_j) has valuation −v_p(α^{r_j}−1), since the numerator 2^{r_j−1}ζ^{−r_j} is a p-unit (p ∤ 2).
- V_{r_j} picks up only the λ = r_j term, with coefficient 1.
- V_1 and V_{r_i} (i < j) are integral.
- 1−ζ is a p-unit by (a).
- So v_p(a_{r_j}) = −v_p(α^{r_j}−1), and the a_{r_i} are integral.

Therefore I_{r_j} | u_j. Every integrality claim needed is correct. As a sanity check, brute force found no nontrivial relation for d=2, r=(5,7,11) and (7,11,13), and for d=3, r=(11,13,17) with |u_i| ≤ 62 (mech_out.txt).

**Proposition anti.**
- Window activity: β_{q−1} = β_{q+r} = 1 isolate positions q..q+r, and the inner pattern (1,0,…,0) or (0,…,0,1) gives (1,r) or (r,1). The probability is 2^{−r−1}, and the two states are equally likely.
- Windows are disjoint and β is i.i.d., so after conditioning on everything except the states of the active windows, the states are independent and uniform.
- Because q ≡ 0 mod d, ζ^q = 1. Lemma swap shows the effect of each window does not depend on the others, so U is affine: U = C + Σ (a_{r_i}/2) W_i.
- Placement: consecutive windows advance by at most r+1+d, so the hypothesis M−2−d ≥ Σ N_i(r_i+2+d) is sufficient.
- Injectivity: u_i = (w_i − w_i')/2 ∈ Z with |u_i| ≤ K_i < B, so Lemma indep applies.
- Binomial bound: C(K,⌊K/2⌋)2^{−K} ≤ K^{−1/2} holds for all K ≥ 1 (even K by 1/√(πn); odd K needs πn ≥ 2n+1, which holds for n ≥ 1).
- Chernoff: δ = 1 gives e^{−μ/3}, and δ = 1/2 gives e^{−μ/8}. 2μ ≤ B, and μ ≥ B/2 − 1. Outside the bad events, K_i > (B−2)/4 > 1 when B > 6.
- The final bound 2s·e^{−(B−2)/16} + (4/(B−2))^{s/2} follows. All correct.

**Proof of Theorem 1.** I rechecked each inequality:
- 2^{4R} ≤ M/log2⁴M and 2^R ≥ M^{1/4}/(2 log2 M).
- There are ≥ R/(2 log R) primes in (R, 2R] (PNT).
- 2^R/(8R) ≤ B ≤ 2^{2R}/(3R) and N_i ≤ 2^{4R}/(3R).
- Σ N_i(r_i+2+d) ≤ R·2^{4R} ≤ M/log2³M.
- log((B−2)/4) ≥ (1/5) log M.
- s/2 ≥ R/(5 log R) ≥ log2 M/(25 log log M).

Each holds for large M. Summing over blocks also works: the small blocks contribute ≤ X^{1/2}, the bound is eventually decreasing in M, and evaluating at M ≈ ½ log2 X gives the (log log X)²/log log log X exponent with a smaller c. The Remark's (log X)^{−s(1−ε)/4} is consistent: the computation gives exponent s/(4(1+ε)) − o(1).

**Lemma monoid.** Closure and right cancellation follow from (concat) since t ≠ 0. Factorization uses the shortest zero prefix (a prefix in parts). Uniqueness follows from irreducibility. Z = 1/(1−I) follows. Correct.

**Theorem 2, part 1.** U_{c^d} = U_c·(1+ζ^k+…) = 0. k0 = ⌊log2 X/d⌋ ≥ 2, and one of k0, k0−1 is not divisible by d. Then 2^{k−1} ≥ X^{1/d}/8. Correct.

**Theorem 2, part 2.** The recursion i_M = z_M − Σ i_j z_{M−j} is correct. Truncation I_L ≤ I coefficientwise gives 1/(1−I_L) ≤ 1/(1−I) coefficientwise. Aperiodicity holds: the gcd is 1 in every case (i_2 = i_3 = 1 for d=2; supports checked for d=3,4,6). All i_M ≥ 0 for all four data files. The only problem is the exponent rounding in item 1. The coefficients of 1/(1−I_34) satisfy c_n x0^n → 0.0916, consistent with a simple dominant pole. The Galois-invariance remark (the zero set depends only on the order of ζ) is correct, since U(n, σζ) = σ(U(n, ζ)).

## Computations reproduced

- **Rigor bound, d=2** (bound_x0.py): log2(34·D) = 364.59 < 380. The 8 primes used by cnt.c (largest primes ≤ 2^61−1) have product 2^488.0 > 2^480 > 2·34·D. The claim is correct.
- **Rigor bound, d=3,4,6** (supplement dbound.py, rerun): φ log2(30·D') = 1117, 1114, 1117, all < 1120. cntz.c with 22 primes ≡ 1 mod d just below 2^61 gives ∏p_j > 2^{1341}. The degree-one argument is sound: ∏p_j | N(β) and |N(β)| ≤ (LD')^φ, because every conjugate of D'γ(λ) has modulus ≤ D'·2^{λ−1}/(2^λ−1). The claim is correct, given that cntz.c was run with NP=22, which the paper states but the supplement does not record (there is no command line). My independent run with 22 *different* primes agrees exactly, see below.
- **Exact counts from the definition** (exact_depth.py): the digits → depths → U·D integer pipeline at t=−1, for every m of size ≤ 22. Matches c34.txt rows 1–22 exactly.
- **Exact counts in Q(ζ)** (exact_z.py): DFS for d=3,4,6 with M ≤ 17. Matches z{3,4,6}_30.txt.
- **Independent mod-prime recount** (mycnt.c, mycntz.c): different primes (just below 2^62, 7 for d=2 and 22 for d=3,4,6), V_r computed directly rather than recursively, and different code. Results: **c34.txt matches exactly for all M ≤ 34**, and **z3/z4/z6_30.txt match exactly for all M ≤ 30**. My prime sets also satisfy the rigor bound (2^{433} > 2^{366} and 2^{1363} > 2^{1117}), so this is a second rigorous computation.
- **Run formula vs Hankel determinants** (hankmod.c + run_vs_hankel.py): det[S(i+j,ζ)] modulo two primes ≈ 2^62 (ζ ↦ an element of order d) for 2 ≤ n ≤ 300 and d = 2,3,4,6, compared with exact U(n,ζ) = 0. There were 0 mismatches. The numbers of zeros up to 300 are 26, 6, 10, 5. The counts up to 256 (24, 6, 10, 5) match the cumulative column at M=8 of the data files. This checks the data against the definition of H itself, not only against U.
- The table in Section 5 and the claim 3.35 ≤ z_M M²/2^M ≤ 3.67 (20 ≤ M ≤ 34) are confirmed.

## Files

- bound_x0.py: rigor bound for d=2, i_M, exact-bisection x0, −log2 x0. Run it as `python3 bound_x0.py <counts file>`.
- exact_depth.py, exact_depth_{19,22}.txt: exact counts from the depth definition.
- qz.py, exact_z.py, exz*_17.txt: exact Q(ζ) arithmetic and counts.
- mech.py, mech_out.txt: eq. (runs), swap and concatenation identities, Lemma prim numerics, Lemma indep brute force.
- mycnt.c / my34.txt and mycntz.c / myz{3,4,6}_30.txt: independent rigorous recounts.
- hankmod.c, hank_d*.txt, run_vs_hankel.py: Hankel determinants vs the run formula.
