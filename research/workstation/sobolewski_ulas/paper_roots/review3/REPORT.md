# Referee 3 report: extension of Theorem thm:cert(ii) to n ≤ 256 (compositions of length 8)

Scope: only the extension from n ≤ 128 to n ≤ 256. main.tex and supplement/ were not modified. All scripts and logs are in `paper_roots/review3/`. Total compute was about 25 minutes, single-threaded.

## Verdict
The extension is correct. Every number and polynomial in the new statement and proof reproduced. I found no mathematical error. One optional improvement: the exception (2,1,1,1,1,2) certifies with a larger state cap (see 3c).

## 1. Reduction and the 235 retained factors (`r1_survey8.py`, `r1_survey8.log`, `r1_survey8_sympyall.log`)
- I wrote my own program, not using survey.py. U(n,t) is built from the binary word of m = n−1 (1 ≤ m ≤ 255) via the depths λ_i of Section 2. The denominators are cleared by ∏(t^λ−2^λ), and the numerator is factored twice: once by flint and, independently, by SymPy for all lengths. Discarded factors are the cyclotomic ones and the "twice cyclotomic" ones (f(2x) a constant times a cyclotomic polynomial), with **no bound on l**. survey.py only discards divisors of t^l−2^l for l ≤ 9.
- Result: **235 retained factors** for the 236 primitive compositions of length ≤ 8, and **120 of length 8**. Every primitive composition except (1) has exactly one retained factor; (1) has none, since U = 1/(t−2). **No factor is shared** between two compositions. SymPy and flint give the same factors.
- My set equals `supplement/facmap_9.pkl` restricted to length ≤ 8 (235 entries, same compositions). It also equals the length-≤8 part of `sch62/facmap_16.pkl`. No factor in facmap_16 occurs both for a length-≤8 composition and for a longer one.
- The logical reduction in the proof is sound. n ≤ 256 means m ≤ 255 has bit length ≤ 8. t ∉ E. The repetition factor (1+t^{|d|}+…) has only roots of unity as roots. So the minimal polynomial of t is the retained factor of the unique primitive d.

## 2. cert8.log and the displayed polynomials
- cert8.log has 120 entries, one per length-8 factor: 117 `ok` and 3 "too many states", with no "NOT CERTIFIED" line. The failures are exactly (1,1,1,1,1,1,2), (1,1,1,2,1,2) and (2,1,1,1,1,2). cert7.log adds the failures (1,1,1,1,2) and (1,1,1,1,1,2). That gives 113 + 117 = **230** certified factors.
- Transcription: the ascending tuples in the pickle match the five displayed polynomials in the order the proof lists the compositions:
  - (1,1,1,1,2) → (2,3,3,3,3,2,1)
  - (1,1,1,1,1,2) → (2,1,2,1,2,1,1)
  - (1,1,1,1,1,1,2) → (2,3,3,3,3,3,3,2,1) = t^8+2t^7+3t^6+3t^5+3t^4+3t^3+3t^2+3t+2
  - (1,1,1,2,1,2) → (2,1,2,1,1,2,1,1) = t^7+t^6+2t^5+t^4+t^3+2t^2+t+2
  - (2,1,1,1,1,2) → (2,2,1,1,2,2,1) = t^6+2t^5+2t^4+t^3+t^2+2t+2

  All five are correct.
- State counts over the 230 `ok` lines of cert7.log + cert8.log: **median 7, maximum 18,835**, as stated. The maximum is (1,1,1,2), which has length 5 and so is unchanged from before. The length-8 maximum is 3,775, for (2,2,1,1,2).
- Smallest root moduli outside the unit circle: 1.0560 and 1.0330 for the first two exceptions, so "about 1.06 and 1.03" is correct. For the new three they are 1.0211, 1.0276 and 1.1733; the last factor also has a root of modulus 0.988. The parenthetical rightly restricts the modulus explanation to the first two.

## 3. Independent spot checks
**(a) My own backward search** (`r2_cert_indep.py`). I wrote it from the description in Section 6, not from cert.py. Field elements are rational coordinate vectors with a companion matrix (fmpq_mat), embeddings are acb at 200 bits, discards happen only when certain, r > R is excluded per state using |W_r−W_R| ≤ tail, and the graph check is acyclicity plus enumeration of 0→0 paths.
- I ran **all 120** length-8 factors at R = 60 with a cap of 20,000 (`r2_len8_R60.log`). 117 are certified, each with the single path equal to its composition, unres = 0 and an acyclic graph. **All 117 state counts are identical to cert8.log.** The same three fail by exceeding the cap.
- With R = 80, on 7 factors including the largest (`r2_subset_R80.log`), all are certified. The counts differ slightly, as expected because C_ι changes with R (3,761 vs 3,775; 366 vs 368).

**(b) Zero sets directly from Hankel determinants mod p** (`r3_direct_det.py`, `r3_direct520.log`). This does not use the run formula. For n = 2…520 I computed det[S(i+j,a)] mod p at a root a of f, for two primes p ≈ 2^62.
- I checked 8 factors: (2,2,1,1,2), (1,2,1,2,1,1), (1,2,1,1,1,2), (2,1,2,1,2), (1,1,2,1,3), (8), and two of the exceptions, (1,1,1,2,1,2) and (2,1,1,1,1,2).
- In every case the zero set is exactly the predicted single n, the one with comp(n−1) = c: 212, 183, 215, 220, 238, 256, 219 and 213. Both primes agree, and there are no zeros for 257 ≤ n ≤ 520.

**(c) Larger cap on an exception.** With a cap of 80,000, the factor of (2,1,1,1,1,2) (t^6+2t^5+2t^4+t^3+t^2+2t+2) **certifies with 52,696 states**. My program gives this (`r2_fail_cap80k.log`), and so does the supplement's own unchanged `cert.py`, imported by `r4_certpy_one.py` (`r4_certpy_one.log`, 9 minutes): unresolved = 0, no cycle, single path (2,1,1,1,1,2). If the authors want it, they can drop this polynomial from the exceptions. That needs a logged cert.py run in the supplement, and the cap in the text and README raised. As written the theorem is correct, only weaker than it could be. I did not try the other two new exceptions, whose roots lie at about 1.02 and 1.03, with a larger cap.

## 4. Text
- The statement, proof and abstract read correctly and are consistent. Phrasing like "n ≤ 256 ↔ length ≤ 8", "235 / 230 / five", "cert7.log (length at most 7) and cert8.log (length 8)", and listing the compositions "read from the bottom" in the same order as the displayed polynomials all check out. No stale "128", "115 factors" or "two polynomials" is left, except the "115 factors" in the AI paragraph, which correctly describes the earlier read.
- The AI-disclosure sentence ("The extension … was made after that read, with the corrected program unchanged") is accurate: supplement/cert.py is identical, apart from comments, to the referee-2 fixed version review2/r6_cert_fixedmax.py. If this check is to be acknowledged, add a sentence saying that a third sub-agent recomputed the 235 factors, re-ran the length-8 search with its own program (same state counts), and checked zero sets from determinants for n ≤ 520.
- Optional: README.txt could say that cert8.log was produced by "cert.py facmap_9.pkl 8 20000 8", as the paper's text implies.
- Housekeeping, harmless: cert.py's mtime (14:43:42) is 19 seconds later than cert7.log's (14:43:23). Its code lines match the fixed version, so presumably only the comment header changed. cert8.log (15:14:59) postdates cert.py.

## Files
- /data/projects/math/sobolewski_ulas/paper_roots/review3/r1_survey8.py, r1_survey8.log, r1_survey8_sympyall.log, mine_len8.pkl
- /data/projects/math/sobolewski_ulas/paper_roots/review3/r2_cert_indep.py, r2_len8_R60.log, r2_subset_R80.log, r2_fail_cap80k.log
- /data/projects/math/sobolewski_ulas/paper_roots/review3/r3_direct_det.py, r3_direct520.log
- /data/projects/math/sobolewski_ulas/paper_roots/review3/r4_certpy_one.py, r4_certpy_one.log
