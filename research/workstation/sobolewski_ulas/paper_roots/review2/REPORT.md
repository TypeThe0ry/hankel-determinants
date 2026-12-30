# Referee report 2: Section 6 ("Schubr's conjecture for individual roots", `sec:cert`) and `supplement/cert.py`

Scope: Section 6 of `paper_roots/main.tex`, with the parts of Sections 2 and 5 it uses, and
`supplement/cert.py`, `survey.py`, `cert7.log`, `facmap_9.pkl`. I did not edit `main.tex` or `cert.py`.
My scripts and logs are in `paper_roots/review2/`.

## Verdict

I found no mathematical error, and no bug that could make `cert.py` certify a factor wrongly.
Theorem `thm:cert` (i) and (ii) are correct as stated, on the usual terms for a computer-assisted proof.
I reproduced every logged number independently:
- (i): 14 states, one elementary loop labelled 2. My check uses exact rational arithmetic only.
- The 115 retained factors.
- 113 of the 115 certified.
- Median 7 states, maximum 18,835.

I found one technical rigor flaw in `cert.py`: Python `max()` applied to Arb balls. Its effect is at most about 2^-250, and I re-ran with the flaw fixed and got line-by-line identical output. The rest are exposition points.

## 1. Mathematics

**State recursion and orientation.** I checked this. With runs at positions [q_{k-1}, q_k-1] from the bottom and λ_i = q_k - i, run k contributes
sum_{λ=1}^{r_k} t^{q_k-λ} γ(λ) = t^{q_{k-1}} V_{r_k}, so U_c = Σ_k t^{q_{k-1}} V_{r_k}.
From the definition of σ_k:
σ_k = t^{-r_k} σ_{k-1} + t^{-r_k} V_{r_k} = t^{-r_k} σ_{k-1} + W_{r_k},
and the inverse form σ_{k-1} = t^{r_k} σ_k - V_{r_k}.
Since U_c = t^{q_s} σ_s and t ≠ 0, U_c(t) = 0 iff σ_s = 0. Compositions correspond bijectively to integers m = n-1 ≥ 1, because the top run is a run of 1s and the runs alternate. Forward paths 0 → … → 0 with labels r_1, …, r_s are exactly the bottom-first compositions with U_c(t) = 0.

**Lemma `lem:bound`.** Correct.
- Decay: the term ~ 1/(2|t|^λ) if |t| < 2, and ~ (2/|t|^2)^λ / 2 if |t| > 2.
- Induction: |σ_k| ≤ |t|^{-r_k} C + M ≤ C/|t| + M = C.
- The lemma holds with M replaced by any upper bound M' ≥ sup|W_r|. The program uses such an M' (see §2).

**Every state on a zero path lies in B.** Correct. A state on a 0→0 path is reachable from 0, so the lemma applies.

Two minor exposition points:
- Kronecker's theorem needs t to be a nonzero algebraic integer and not a root of unity. Both are assumed.
- Any nonempty subset S of the embeddings with |ι(t)| > 1 gives a valid B. This matters because the program uses only the embeddings for which |z| > 1 is *certain*. The text should define B relative to such a set S. The parenthesis "the case |ι(t)| = 2 does not occur below" then becomes unnecessary: such an embedding can simply be left out of S. (The program instead aborts the whole factor, which is safe but needlessly strict.)

**Excluding run lengths r > 60.** Correct.
- |t^r σ - V_r| = |t|^r |σ - W_r| ≥ |t|^{61} (|σ - W_60| - |W_r - W_60|).
- |W_r - W_60| ≤ Σ_{λ>60} |t^{-λ} γ(λ)| ≤ tail.

So if (|σ - W_60| - tail) |t|^{61} > C at one embedding in S, no predecessor with r > 60 lies in B.

**Logic of the certificate.** Correct.
- Every state on a 0→0 path has its predecessor on the same path. So a backward BFS from 0, restricted to B and complete in r, finds all such states and all edges between them.
- Every edge in the graph is an exact identity in L. So every 0→0 path in 𝒢 is a genuine zero composition, and conversely.
- If no cycle avoiding 0 is reachable from 0 and reaches 0, every elementary 0→0 path (one not meeting 0 in between) is simple. The DFS enumerates all of them.
- If the only elementary path is labelled c, the zero compositions are exactly c^j.
- Theorem `thm:run` then gives the conjecture for t, which applies because t ∉ E.
- The result holds for all conjugates at once, since everything is computed in Q[x]/(f).

**Reduction in (ii).** Correct.
- n ≤ 128 means n-1 ≤ 127 has at most 7 binary digits.
- t ∉ E, so Theorem `thm:run` gives U_w(t) = 0.
- t is not a root of unity, so U_{d^j} = U_d·(1 + t^{|d|} + …) gives U_d(t) = 0 with d primitive.
- t is not a pole, so its minimal polynomial divides the numerator. It is neither cyclotomic nor a factor with all roots in E, so it is a retained factor.

Small gap in wording: the proof cites "Section 5", whose survey used facmap_16 (discarding factors of t^ℓ - 2^ℓ for ℓ ≤ 16). `cert.py` used facmap_9 (ℓ ≤ 9). The two sets of retained factors for length ≤ 7 could in principle differ by factors of t^ℓ - 2^ℓ with 9 < ℓ ≤ 16. I checked independently that they do not (see §3, r4). Even if they did, such a factor would have roots of modulus 2, and `cert.py` would have returned 'near |t|=2', not a false certificate. The proof should say that the 115 factors come from `survey.py 9` / `facmap_9.pkl`. The README already says so.

**Termination.** The paper says "provided a search terminates", and that caveat is needed: I see no general termination guarantee. The archimedean bounds alone do not make B ∩ (backward orbit) finite. The denominators of the V_r involve the factors t^λ - 2^λ, whose valuations at odd primes or at primes with v_p(t) = v_p(2) can grow with λ. Not an error; the wording is right as it stands.

## 2. `cert.py`, line by line

**Correct points:**
- **Field arithmetic.** `md = a % f` gives the canonical representative, so the state keys (`tuple(coeffs)`) are exact.
- **Recursions.** `V_r = x·V_{r-1} + γ(r)` is correct. `inv` comes from xgcd; it returns `None` and would crash, not mis-certify, if f were reducible.
- **Embeddings.** `f.complex_roots()` (Arb, 256 bits) gives rigorous enclosures. `exp` keeps the roots with `abs(z) > 1` certain, a valid subset S.
- **Tail formula.** For λ > 60:
  |t^{-λ}γ(λ)| ≤ 2^{λ-1} / (|t|^λ · | |t|^λ - 2^λ |) = q^λ / (2(1 - ρ^λ)) ≤ q^λ / (2(1 - ρ^{61})),
  with q = 1/|t|, ρ = |t|/2 if |t| < 2, and q = 2/|t|^2, ρ = 2/|t| if |t| > 2. The sum gives `tail = q^61 / (2(1-ρ^61)(1-q))`, as coded.
- **Bound.** `M = max_{r≤60}|W_r| + tail ≥ sup_r |W_r|`, and `C = M/(1-1/|t|)`. Correct, up to the issue under Bugs below.
- **Comparisons.** Arb comparisons are True only when certain (I checked: `arb(1,0.1) > arb(1.05,0.1)`, `<` and the reverse are all False). `ok()` drops a state only if |ι(p)| > C is certain, so states are kept conservatively. `large_r_excluded` needs `d > 0` and `d·|t|^61 > C` both certain. It uses 2·tail where tail would do, which is harmless.
- **Coverage.** Every state enters the frontier exactly once, including 0, and is tested for large r. Edges are recorded for old and new predecessors alike, including self-loops at 0.
- **Paths, cycles and orientation.** `can` is the set of nodes forward-reachable from 0 within the recorded edges. Since every BFS node reaches 0, these are exactly the nodes on 0→0 paths. The DFS over backward edges from 0 enumerates all simple elementary paths and detects any cycle among nonzero nodes in `can`: take a shortest path to a cycle node, then go round the cycle. Backward DFS labels come out as (r_s, …, r_1), the top-first composition, and are compared with `exp = reversed(c)`. `survey.py` stores c bottom-first (`for r in c: s += t**p*VD[r]; p += r`). So the orientation is right.
- **Fail-safe paths.** The cap `len(paths) > 50`, `maxstates`, a `RecursionError`, 'near |t|=2' and 'no expanding place' all lead to "not certified" or a crash, never to a false certificate.

**Bugs or rigor gaps:**
1. *`M = max(abs(W[r]) for r in range(1,RM+1)) + tail` is not rigorous.* Python's `max` replaces the current maximum only if the comparison is certainly larger. With overlapping balls it keeps the earlier ball, whose upper end can be below the later value. Demonstration: `max(arb(1,0.1), arb(1.05,0.1))` returns the first ball. So C can be underestimated by up to about twice a ball radius, roughly 2^-250 relative here. Effect: a state with |σ| within about 1e-70 of C could be pruned wrongly. Fix: `M = functools.reduce(arb.max, [abs(W[r]) ...]) + tail`, since `arb.max` is rigorous. I ran exactly this one-line fix (`review2/r6_cert_fixedmax.py`, otherwise byte-identical). The output (`r6_fixedmax.log`) is line-by-line identical to `cert7.log`: certified 113 of 115. So the logged results are unaffected. `min/max(az, arb(2))` is fine, because |az - 2| ≥ 1e-6 has been established at that point.
2. *Not a bug, but strict.* 'near |t|=2' aborts the factor instead of dropping that embedding from S. Similarly, an embedding with |z| uncertain near 1 is dropped, which is fine.
3. *Cosmetic.* The `maxstates` default is read from `sys.argv[3]` when the function is defined. `nodes={(): zero}` is unused. The final verdict depends on `res['paths'] == [exp]` being in the same order. That is fine, since there is exactly one path.

## 3. Independent checks (`review2/`)

- **`r1_gauss_cert.py` (logs `r1_R60.log`, `r1_R100.log`).** Fully exact proof of (i) for t = -1+i, with no flint and no floating point.
  - Arithmetic is in Q(i) with Fractions. |σ|^2 is an exact rational, the same at both embeddings.
  - C is a rational upper bound, built from max_{r≤R}|W_r|^2 (exact) plus a rational tail bound Σ_{λ>R} 1/(2(2^{λ/2}-1)), using rational bounds for √2.
  - Large r is excluded with rational lower bounds. Cycles are found by topological sort; elementary paths by forward DFS, labels bottom-first.
  - Result for R = 60 and R = 100: **14 states, 0 unresolved, acyclic, the only elementary path is (2,), CERTIFIED.** C ≈ 0.7634 and M ≈ 0.22361.
  - Also asserts V_2(-1+i) = 0 exactly.
- **`r2_direct_mod.py`.** Zero sets computed directly from the Hankel determinants, without the run formula.
  - It evaluates H(n,a) mod p at a root a of f mod p, for two primes near 2^61. A nonzero value proves f ∤ H(n,·); zero at both primes is strong evidence.
  - Prediction: f | H(n,·) iff the bottom-first composition of n-1 is c^j.
  - **t = -1+i, n ≤ 640:** zeros at {4, 13, 52, 205}, exactly the n with every run length 2. No mismatch.
  - **Other factors, n ≤ 320, no mismatch:** (1,2) {7, 55}; (2,1) {5, 37, 293}; (3) {8, 57}; (1,1,2) {14, 211}; (1,1,1,2) {27}; (2,1,2) {28}; (2,1,1,2) {53}; (3,1,2) {56}; (1,1,2,1,2) {110}; (1,2,1,1,1,1) {87}.
  - I also ran the two excluded sextics, (1,1,1,1,2) giving {54} and (1,1,1,1,1,2) giving {107}. These agree with the conjecture as far as computed.
- **`r3_indep_cert.py` (`r3_all7.log`).** My own implementation of the search from the paper's description only.
  - Exact Q[x]/(f) arithmetic via multiplication matrices with Fractions. Embeddings via mpmath at 60 digits with a relative safety margin of 1e-25. This is not interval-rigorous; it is an independent cross-check.
  - Different parameters: R = 100 direct run lengths, tail beyond 100.
  - Result: **113 of 115 certified.** Each certified factor has exactly one elementary path, labelled by its own bottom-first composition, with 0 unresolved states and no cycle. The two that fail are the same two (1,1,1,1,2) and (1,1,1,1,1,2); they exceeded the cap (25,000 states for the first, 5,000 for the second).
  - State counts are equal to or slightly below those in `cert7.log`, as expected since my C is slightly smaller (R = 100). For example, 18,031 vs 18,835 for (1,1,1,2); 1,763 vs 1,771 for (1,1,2); 2,629 vs 2,638 for (2,1,1,2); 14 for (2).
  - Lengths ≤ 6 are in `r3_all7.log`. That run was stopped by a time limit while still in the (1,1,1,1,1,2) search, so length 7 was redone in `r3b_len7.py` / `r3b_len7.log` (62 of 63).
- **`r4_survey7.py` (`r4_survey7.log`).** Independent SymPy recomputation of the retained factors of all primitive compositions of length ≤ 7. It discards cyclotomic factors and factors with all roots in E, testing f(2x)/2^d for cyclotomicity at every order ℓ, not just ℓ ≤ 9 or 16.
  - Result: **115 factors, the same set as `facmap_9.pkl` with the same compositions, none shared by two compositions.**
- **`r6_cert_fixedmax.py`.** See bug 1: identical to `cert7.log`.
- **`r5_bigcap.py`.** The unmodified `cert.run` on the two excluded factors with a cap of 150,000 states. (1,1,1,1,2) still gave "too many states" after 1,503 s. The run for (1,1,1,1,1,2) did not finish within my 3,000 s limit. So the two exclusions are real limits of the method at this size, not an artefact of the 20,000 cap.
- **Log statistics.** Over the 113 certified entries of `cert7.log`, the median is 7 states and the maximum 18,835, both as stated. The two excluded polynomials are the facmap_9 factors of (1,1,1,1,2) and (1,1,1,1,1,2), as stated. Their smallest root moduli above 1 are 1.0560 and 1.0330, matching "about 1.06 and 1.03". They also have conjugates of moduli 1.059 and 1.265, and 1.155 and 1.185.

## 4. Exposition

1. Define B relative to a chosen nonempty set S of embeddings with |ι(t)| > 1 (see §1). Say that the program uses an upper bound C'_ι = (max_{r≤60}|W_r| + tail)/(1 - |t|^{-1}) in place of C_ι, and that the lemma holds with it.
2. "the labels of the paths from 0 to 0 in the finite graph 𝒢, read in reverse": say which direction. In the forward direction σ → t^{-r}σ + W_r, the labels read in order are the bottom-first composition. "Read in reverse" refers only to the order in which the backward search meets them.
3. Proof of (i): "the only path from 0 to 0" should be "the only path from 0 to 0 not passing through 0 in between, the loop labelled 2". Paths through 0 give 2^j.
4. Proof of (ii): cite `survey.py 9` / `facmap_9.pkl` for the 115 factors, or note that they coincide with the length-≤7 part of the Section 5 survey (verified here).
5. "have roots of modulus about 1.06 and 1.03": say "whose roots closest to the unit circle (outside it) have modulus about 1.06 and 1.03".
6. Briefly say what is computed exactly and what is ball arithmetic: states exact in Q[x]/(f), embeddings in Arb at 256 bits. Mention that "certain" comparisons are used in both directions (pruning and large-r exclusion).
7. Fill `REFEREE2-PLACEHOLDER` in "Use of AI tools".
8. `supplement/README.txt` still has the old title ("…are dyadic units up to a square root of 2"). Update it to the current title.
9. Optionally fix bug 1 in `cert.py` (one line) and re-log, or mention that the re-run with `arb.max` gives identical output.

## Environment note (not about the paper)
Near the end of this review, the volume holding `/tmp` ran out of inodes (ENOSPC on `/tmp/claude-0`). After that, Bash commands could not start. I ran the last job (`r3b_len7.py`) through another process tool, with output written to `review2/`. I deleted nothing. Someone should free inodes on `/tmp`.
