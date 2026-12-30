# Referee report 4: Section 6 (Lemma lem:disc, cert3.py, Theorem thm:cert (ii)-(iii))

## Verdict
Lemma lem:disc is correct. cert3.py is rigorous: every step that could go wrong fails safe, so a wrong certificate cannot come out of it. The numbers for (ii) and (iii) match the logs, and my independent reruns reproduce them. There is **one factual error** (the state count in (i)) and a few places where the text and the code differ slightly. All are easy to fix, and none affects the theorem.

## Errors (fix required)
1. **Thm (i), proof: "the search ends with 14 states".** That count comes from the old program cert.py (cert7.log line 1: `ok (2,) 14`). With cert3.py, the program this paragraph now describes, the search ends with **3** states: disc6.log has `ok (2,) 3`, and I reran it with the same result. My exact check in Q(i) (below) also gives 3. Fix: write "3 states (including 0)". Alternatively, keep 14 and add "with cert.py".

## Text vs. code (code is correct; align the text)
2. **r>60 exclusion.** The text says |ι(σ)−ι(W_60)| − T_ι. The code (line 51) subtracts `2*tail`. That is still valid, just more conservative. Fix: either write 2T_ι, or say "minus T_ι (the program subtracts 2T_ι)".
3. **"near |t|=2".** Line 30 returns `'near |t|=2'` for the whole factor as soon as one certainly-expanding root has |z−2| < 1e-6 for certain. This is how (iii) describes it, and it is correct. The two roots involved have |t| = 2.000000455… for (1,6,1,1) and 2.000000491… for (7,1,1). Suggestion, not required: you don't have to decline the whole factor. Dropping such places from S is rigorous, because S only needs to be nonempty and the other expanding places remain. That may certify these two factors.

## Line-by-line check of cert3.py (all OK unless noted)
- V_r = tV_{r−1} + γ(r) and W_r = V_r/t^r agree with the definitions. States are exact in Q[x]/(f), and canonical keys make the test p = 0 exact.
- S = `exp`: roots from `complex_roots()` (isolating balls) with `abs(z)>1` certain. S is nonempty, otherwise the program returns. Places where |z|>1 is uncertain are simply left out, which is allowed.
- Tail T (lines 32–33): for λ>60, |t^{−λ}γ(λ)| ≤ q^λ/(2(1−ρ^λ)) ≤ q^λ/(2(1−ρ^{61})), with q = 1/|t|, ρ = |t|/2 when |t|<2, and q = 2/|t|², ρ = 2/|t| when |t|>2. Summing over λ ≥ 61 gives exactly the code's `tail`, which bounds sup_{r>60}|W_r − W_60|. Correct.
- Line 29 uses Python's `max`/`min` on arb, the same pattern the previous referee flagged. Here it fails safe. If 2 vs |z| is certain, the result is right. If not, then mx = mn = az, ρ = 1, and `tail`, and hence R, becomes infinite or NaN. Then no state is ever discarded and `large_r_excluded` never succeeds, so the factor cannot be certified. Even so, replace it with an explicit branch or `arb.max`/`arb.min`. Line 34 (`M`) is dead code, and the header comment about "arb.max for M" is stale.
- R (lines 36–40): c is the exact midpoint, so it is a fixed complex number. The candidates are the Lemma quantities for r ≤ 60, the r>60 bound (|W_60−c| + T + |c||τ|^{−61})/(1−|τ|^{−61}) (valid by the triangle inequality and 1−|τ|^{−r} ≥ 1−|τ|^{−61}), and |c|. `arb.max` returns a ball whose upper end bounds every candidate, so taking R_ι = that upper end satisfies the hypotheses of the Lemma.
- `ok` discards p only if `abs(ev(p,z)-c) > R` is certain for some place, i.e. the true |ι(p)−c| exceeds R_ι. The kept set is therefore a superset of B. Extra states are harmless, because every edge in G is a genuine algebraic edge.
- `large_r_excluded`: requires d > 0 and |τ|^{61}d > R + |c|. A predecessor in B has |ι(p)| ≤ R + |c|, and |ι(p)| = |τ|^r|ι(σ)−W_r| ≥ |τ|^{61}d. Correct. It is applied once to every state, including 0, because each new state enters the frontier exactly once. If any check fails, `unresolved` > 0 and the factor is not certified.
- BFS: edges point from the later state to the earlier one. Hitting the cap returns a string, which never counts as certified.
- Final check: `can` is the set of states lying on a backward cycle through 0. The DFS lists every simple 0→0 path and flags any revisit of a nonzero node, including self-loops. Any cycle among nonzero nodes of `can` is reached through a shortest path from 0, so it is detected. Truncation at more than 50 paths gives more than one path, so the factor is not certified. The backward labels are (r_s, …, r_1), so comparing them with `reversed(c)` (c read from the bottom) is right. "certified" requires unresolved = 0, no cycle, and paths == [reversed(c)].

## Numbers vs. logs (all match)
- facmap_9.pkl has 487 factors; by number of digits: 1, 3, 6, 15, 27 (sum 52), 63, 120, 252. 52 + 63 + 120 = 235.
- disc6: 52 of 52, max 21,437 for (1,1,1,1,2). disc7: 63 of 63, max 15,597 for (1,1,1,1,1,2). disc8: 119 of 120, max 162,438 for (1,1,1,2,1,2), failure (1,1,1,1,1,1,2) "too many states". No "NOT CERTIFIED" lines anywhere.
- disc9: 249 of 252. Failures: (1,1,1,1,1,1,1,2) "too many states", and (1,6,1,1), (7,1,1) "near |t|=2".
- The facmap key for (1,1,1,1,1,1,2) is (2,3,3,3,3,3,3,2,1), i.e. t^8+2t^7+3t^6+3t^5+3t^4+3t^3+3t^2+3t+2 ✓. For (1,1,1,1,1,1,1,2) it is (2,1,2,1,2,1,2,1,1), i.e. t^8+t^7+2t^6+t^5+2t^4+t^3+2t^2+t+2 ✓. The degrees for (1,6,1,1) and (7,1,1) are 19 and 25 ✓.
- hard_111212.log (162,438 states) and hard_211112.log (2,363 states) agree with disc8.
- "Five to one" in the AI-tools paragraph ✓: cert7 had 2 failures and cert8 had 3.

## Independent reruns (all ok)
- `cert3.py facmap_9.pkl 5 200000 1` gives "certified 25 of 25", and its `ok` lines are identical to the first 25 of disc6.log.
- `cert3_one.py`, with the expected paths: (2) 3 states; (1,2) 5; (2,1,1,1,1,2) 2363; (1,1,1,1,1,1,2,1) 11; (1,1,1,1,1,2,1,1) 56; (1,1,1,1,1,3,1) 7. All have unresolved = 0, no cycle, and the single expected path.
- Independent exact program review4/exact_i.py for t = −1+i. It computes the states and the disc test exactly in Q(i), takes R with a margin from 60-digit mpmath (r ≤ 80 plus a tail), and certifies the r>80 exclusion. Result: c = (1+i)/10, R ≈ 0.38673, **3 states**, the only edge into 0 is the loop r = 2 from 0, and there is no cycle among nonzero states. This agrees with cert3.

## Minor
- README.txt lists `hard_1111112.log`, which does not exist in supplement/. Add the file or remove the mention.
- Lemma lem:disc needs |ι(t)| ≠ 2 only to make the supremum finite (for the existence of R); it could say so. In the proof, the first inequality is τ^{−r}σ + W_r − c = τ^{−r}(σ−c) + (cτ^{−r} + W_r − c). Writing this identity out would help the reader.
- In the text, "T_ι is an explicit bound for Σ_{λ>60} … ≥ sup…" could give the formula q^{61}/(2(1−ρ^{61})(1−q)) explicitly.
