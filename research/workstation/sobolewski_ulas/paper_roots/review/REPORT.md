# Referee report: "The roots of Hankel determinants of weighted binary digit sums are dyadic units up to a square root of 2" (main.tex, draft 24 Dec 2026)

## Summary verdict

I checked every step of the main theorem, both corollaries, the residue proposition and the remark by hand, and found them correct. Every citation I checked against su.txt and zs.txt says what the note claims. I found **one real (small) error**: the final Proposition, and the quoted conjecture, as stated include t = 0, and the claim is false there. The remaining points are exposition: a leftover placeholder, a clash in notation, an undefined Newton-polygon sign convention, and an undefined direction for "composition". My own programs, written without reusing the supplement, confirm all the computational claims, and they also go further than the supplement does (a symbolic run-formula identity and 2-adic tests of the residue proposition).

The main result depends on Schubr's run formula (Zenodo preprint, Theorem 3.3), which has not been refereed. I read its proof (Lemmas 3.1, 3.2, Theorem 3.3) and found no problem, and I verified the identity **symbolically in Z[t]** for 2 ≤ n ≤ 48 (see below). The note should still say clearly that it depends on that preprint.

---

## (a) Mathematical errors or gaps

1. **The final Proposition (l. 140–142) and the quoted Conjecture (l. 134–136) fail at t = 0.** The hypothesis "a root of some H(n,·) that is neither a root of unity nor twice a root of unity" is satisfied by t = 0, since H(n,0) = 0 for n ≥ 3 (checked) and 0 is neither ζ nor 2ζ. But Z_0 ∩ [2, 2^16] = {3, …, 2^16}, which is not the set of n whose composition of n−1 is a power of one fixed composition. The slip is already in Schubr's Conjecture 6.2 (zs.txt l. 602–605); the note copies it. The argument in l. 138 does correctly assume t ∉ E (which excludes 0), so only the statements are affected. **Fix:** in l. 135 and l. 141 add "t ≠ 0" (equivalently, "t ∉ E and t not a root of unity"), and say that this is the intended reading of Schubr's conjecture.

2. **Two implicit steps in the reduction to the survey (l. 138) should be written out.** (i) For t ∉ E we have D(t) = ∏_{ℓ≤16}(t^ℓ − 2^ℓ) ≠ 0. So U_d(t) = 0 holds exactly when the minimal polynomial f_t divides the numerator N_d. (ii) Such an f_t is neither cyclotomic nor a divisor of D, so it is one of the *retained* factors. With (i) and (ii), "retained factors are pairwise distinct" gives "at most one primitive d". At present the note never says what the discarded factors stand for: cyclotomic factors are the roots of unity, and factors of t^ℓ − 2^ℓ are the points 2ζ ∈ E, both excluded by hypothesis. It also does not say that discarding factors only for ℓ ≤ 16 is enough, because only those ℓ appear in the denominator. Without these sentences the logic is correct but can only be followed by reading the code.

3. **Minor: t must be algebraic (l. 38).** "Let K = Q(t)" needs H(n,·) ≢ 0, which follows from SU Prop. 4.8(b). Say so in one clause.

4. **Minor: l. 101 overstates.** "Several terms of U(n,t) share the smallest valuation" is not always true. If n−1 has a single run (case a = 0), or q_1 = 1 (case a = e/2), only one term has the smallest valuation, and these cases are then impossible. That is consistent with Prop. 6: in (a) t̄ would be a root of X^{q_1}, and in (b) the sum would be ū ≠ 0. Better to write "the terms of smallest valuation are …", or to state this consequence explicitly as a small corollary. It is a nice one: if n−1 = 2^{K+1} − 1, then no non-E root has v_p(t) = 0 at any p | 2.

**What I checked by hand, all correct:**
- v_p(t^λ − 2^λ) = λe when a > e, and = λa when a < e. Hence v(γ) = −e, respectively (λ−1)e − λa.
- With λ_i = q_k − i (eq. (eq:q), correct for runs counted from the least significant end), w_i = (2a−e)i + (e−a)q_k − e (eq. (eq:w)).
- Case a > e: a > 0, so the term i = 0 is the unique minimum.
- Case 2a < e: the minimum in each run is at the top, with value a q_k − 2a, strictly monotone in k when a ≠ 0. For p ∤ 2 this case is a < 0.
- Case e/2 < a < e: the run minimum is at the bottom. For k ≥ 2 the difference from the k = 1 value is at least (2a−e)q_1 + (e−a) > 0, so the term i = 0 is the unique minimum.
- These cases leave a ∈ {0, e/2, e}. The case t ∈ E∖{0} is handled correctly.
- Cor. 2: leading coefficient (Gauss), norm/constant term, k = Σ v_2(t_j) ≤ d, and the lattice-point argument for the slope-½ segment (parity also follows from k ∈ Z). Correct.
- Cor. 3: correct. The examples H(3,−1) = 0 (n_1 = 3, k = 1 odd) and H(8,−2) = 0 are verified (8 ∉ {n_k − 1, n_k, n_k + 1}).
- Prop. 6(a): terms with λ ≥ 2 lie in p^e; tops are ≡ t̄^{q_k−2}. Correct. (b): the displayed identity t^iγ = (t^{q_1}/2)u^λ(1 − (2/t)^λ)^{−1} is correct, as are v(u) = 0 and v(2/t) = e/2 > 0, and the geometric-sum dichotomy.
- Remark 7: 2 = −i(1+i)^2; −1+i = i(1+i) and −1−i = −(1+i); t^2 = ∓2i, u = ±i, ū = 1. All correct, and consistent with Schubr §6, where c = (2) for t^2+2t+2, n ≤ 512.

## (b) Citations

All of these check out against su.txt and zs.txt:
- SU Prop. 4.8(b): leading coefficient ±1.
- SU Thm 4.4: H(n_k,t) = ±t^{α_k}(t−2)^{n_k−2}(1+…+t^k).
- SU Thm 4.10: real roots other than 0, 2 are negative (as stated in SU §5).
- SU Thm 5.4: zeros at 2ζ; "in particular" H(n,−2) = 0 for n ≠ n_k − 1, n_k, n_k + 1.
- SU p. 26 question (1): wording correct. It is on p. 26 (page header su.txt l. 1488), at the beginning of §5.
- SU Question 6.3: a uniform archimedean bound |t| ≤ M.
- SU §3: G̃_w(n) is the difference Hankel matrix with last column of ones, matching l. 62.
- SU Thm 4.2 / Prop. 4.3: the recursion.
- Schubr Thm 3.3 (incl. G̃ ≠ 0 off E), Thm 4.3 (geometric factor), Conj. 6.2 (wording copied faithfully), §6 (t^2+2t+2 has c = (2), up to 512).

Small points:
- **l. 97:** A_2 is defined *after* Thm 5.4 in SU ("For each fixed d ≥ 2 consider the set of indices as in Theorem 5.4", su.txt l. 1694). Simpler to cite the "In particular" sentence of SU Thm 5.4 directly.
- **l. 31 and l. 97:** "H(n,0) = H(n,2) = 0 for n ≥ 3 [SU]" has no locator. It is in the bullet list at the start of SU §5 (p. 26). Alternatively give the one-line reason: the Hankel matrix has rank ≤ 2.
- **l. 45:** "2-adic counterpart of the uniform archimedean bound in Question 6.3" is loose: Q6.3 asks for an upper bound on |t|, whereas this is a lower bound on |t|_2. A precise and more useful sentence: by the product formula, the theorem gives |N_{K/Q}(t)| = 2^k ≤ 2^{[K:Q]}. So the geometric mean of the moduli of the conjugates is at most 2, an averaged archimedean bound consistent with SU's conjectured M = (3+√5)/2. Schubr's Prop. 3.5 (|t| < 4) could also be cited here.
- **l. 148:** The bibliography entry for Schubr cannot be checked against the text copy, which has no DOI. Title and date match.

## (c) Exposition

1. **l. 145: the leftover "REFEREE-PLACEHOLDER" appears in the compiled PDF.** It must be removed.
2. **Notation clash on K, k and q.**
   - K is both the number field Q(t) (l. 38, 78, 104) and the exponent in 2^K < n ≤ 2^{K+1} (l. 58, 70; "q_s = K+1" in Prop. 6 sits next to "K = Q(t)").
   - k is used for the run index, for f(0) = ±2^k, for k_p, and for n_k.
   - Rename the field, e.g. F = Q(t), or rename the bit length.
3. **Newton-polygon convention (l. 48, l. 93).** With the usual convention (lower hull of (i, v(c_i))) the slopes are 0, −½, −1. The sentence "These are the negatives of the slopes … (with our sign convention, the slopes)" is garbled. Define the convention once, e.g. "we call −slope the slope", or use the points (i, v(c_{d−i})), and delete the parenthesis.
4. **"Composition" is never defined in the note (l. 135–141).** Schubr reads it from the most significant end. The note numbers runs from the least significant end (l. 70), and survey.py also builds compositions from the low end. This is harmless, because reversal is a bijection on primitive compositions, but say so. For example, Schubr's c = (1,2) for t^3+3t^2+2t+2 is (2,1) in the survey's order.
5. **Title and running head.** "Dyadic units" normally means units at the dyadic primes, which these roots are not (t = 2). Consider "…are {2}-units of 2-adic valuation 0, ½ or 1". The title is also too long for the amsart running head: there are two "Overfull \hbox (115pt)" warnings in main.log, so use \title[short]{…}.
6. **l. 22 (abstract) and l. 47:** write "f ≠ ±t" in the abstract, to match Cor. 2.
7. **l. 130 / newton.py.** The code checks slopes with `x==0 or 1/2<=x<=1`, which is weaker than the claimed {0, ½, 1}. The log (newton16.log) shows only those three values occur, so the claim stands, but the check should match the claim. survey.py contains dead code (`isbad`, `if False` branches) and depends on facmap_16.pkl, which is not shipped; harmless, but worth tidying.
8. **The final Proposition is computer-assisted.** Label it so, and put the l. 138 argument into a proof environment that includes the two steps of (a)2.
9. **Dependence on an unrefereed preprint.** State plainly in the introduction that Theorem 1 is conditional on Schubr Thm 3.3. Optionally, add a half-page sketch of the quotient recursion (Schubr Lemma 3.1/3.2) so that the note is self-contained.

---

## Independent computations (scripts in /data/projects/math/sobolewski_ulas/paper_roots/review/)

All scripts are new; none reuses supplement code. They were run with /root/ai-env/bin/python and python-flint 0.9.0.

| script | what it does | result |
|---|---|---|
| `common.py` | Fraction-free Bareiss determinant over Z[t]; depths; U as numerator/denominator; Newton polygon | — |
| `t1_runformula.py 48` → `t1_runformula48.log` | **Symbolic** identity H(n,t)·D = (−1)^n G̃(n,t)·N in Z[t], 2 ≤ n ≤ 48 (stronger than the note's 5 rational t). Every irreducible factor of G̃(n,t) is t or divides some t^ℓ − 2^ℓ, i.e. G̃ ≠ 0 off E | 0 failures; 0 factors of G̃ outside E |
| `t2_factor.py 44` → `t2_factor44.log` | H(n,t) by Bareiss over Z[t] (no interpolation, no run formula), factored for 2 ≤ n ≤ 44. For every factor ≠ t: monic, f(0) = ±2^k with k ≤ deg, root valuations ⊂ {0, ½, 1}, #(½) even, k = #(½)/2 + #(1). Also H(4,t) = t^2(t−2)^2(t^2+2t+2) with sign +, H(3,−1) = H(8,−2) = H(8,0) = H(8,2) = 0 | 0 violations; nonzero rational roots {−2, −1, 2}; all three valuations occur |
| `t3_residues.py` → `t3_residues.log` | 2-adic test of Prop. 6, using slope-0 residual polynomials over F_2 of f (for (a)) and of the polynomial with roots 2/t_j^2 (for (b)). Applied to all 37 non-E, non-cyclotomic factors of H(n,t), n ≤ 44, and to 4083 factors of the U_c numerators for all compositions with \|c\| ≤ 12 | 0 failures |
| `t3b_control.py` → `t3b_control.log` | Negative control: the same factors paired with wrong compositions | (a) detects 123/182 and (b) detects 66/182, so the test is discriminating |
| `t4_survey.py 16` → `t4_survey16.log` | Re-implementation of the survey: denominators use only ∏_{ℓ≤max λ}; primitive compositions \|c\| ≤ 16; drop cyclotomic factors and factors of ∏_{ℓ≤16}(t^ℓ − 2^ℓ) | 65,242 distinct retained factors (matches the note exactly), 0 shared between compositions, 0 violations of monic / ±2^k / slopes {0, ½, 1} |
| `t5_zeroset_direct.py 260` → `t5_zeroset260.log` | Zero sets n ≤ 260 computed **directly from determinants mod two large primes** at a root of f, without the run formula | t^2+2t+2: {4, 13, 52, 205}, composition (2)^j. t^3+3t^2+2t+2: {5, 37}, (2,1)^j (low-end order). t^2+t+2: {7, 55}, (1,2)^j. Each matches the prediction exactly. t^3+2t^2+2t+2: no zeros (control) |

I also read the supplement scripts. direct.py interpolates through deg+2 points, where deg = n·bitlen(2n−2)+2 exceeds the true degree bound, and it computes root valuations correctly. runcheck.py does what l. 128 says (195 cases). survey.py and newton.py do what l. 130 says, apart from the weaker slope test noted in (c)7.
