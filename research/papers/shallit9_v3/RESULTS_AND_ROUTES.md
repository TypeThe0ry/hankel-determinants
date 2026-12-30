# Shallit Open Problem 9: results so far and routes to a full proof

Written 2026-12-15 (SGT), from MASTER_ROUTE.md (latest merge r1498-M, §§340-345), BRANCHES.md, the round REPORT.md files named below, and shallit9_v2/shallit9/STATUS.md (12-04).
Problem: for the fixed point a of 1->12, 2->23, 3->14, 4->32, is H_n(k) = det(a_{k+i+j})_{0<=i,j<n} nonzero for all n>=1, k>=0?

HONESTY NOTICE. I (the workstation Claude) have read these files; I have NOT re-proved or re-run anything for this document. Almost every theorem below exists only as a Codex statement with a PROOFS.md in its round directory. Tags:
- [PROGRAM] checked by a program (finite computation, or an exact replay of a finite certificate);
- [REPLAYED] re-derived or replayed by a second round or referee (still Codex-level, not human-reviewed);
- [CODEX] stated and "proved" by a Codex round only; no independent check;
- [LEAN] checked in Lean (only trivial facts: see the end of section A).
No full proof exists, no counterexample exists, and nothing below is a published or human-reviewed result.

## A. New mathematical results so far

### A1. Evidence, not proof (finite computation) [PROGRAM]
- All H_n(k) != 0 for 1<=n<=131072, with every k covered by the first-occurrence bound f(m)<=48m-97 (mod 1e9+7 and mod 2^61-1; STATUS.md A3). Verification to n=3,145,728 was set up on GPU1 (MASTER_DIRECTIONS); I did not re-check its result for this document.
- Also: n<=16384, k<=1,048,576 mod 2^61-1 (fastwall); n<=1000,k<=2000; n<=300,k<=10000.
- Factor complexity p(m)=7m-7 for m>=5; no repetition with exponent >2; strong repetitions only for periods 2^j{1,3,5,7} (STATUS.md A4, A5; finite-computation based).

### A2. Exact structure that holds for all n (all-order lemmas)
| Statement (scope) | Round | Tag |
|---|---|---|
| H_{2^j}(2^j) and H_{2^j}(2^j+1) are nonzero for all j (anti-circulant structure, cyclotomic norms, a finite push-forward set that stabilises). Scope: two windows per order 2^j only. | STATUS A6 | [REPLAYED] once (cloud thread); step 4 is a finite computation |
| Letter doubling a_{2i+b}=sigma(a_i)_b. | STATUS A9 | [LEAN], trivial |
| Stabilisation: for fixed n and offset c the infinite dyadic shift tail stabilises exactly; along every ray q*2^j+c the order-n window stabilises once j >= bit_length(c+2n-2)+h(a_q). Scope: all n, but only on those rays/tails. | r170-F, r186-F | [CODEX] |
| Parent-window map: a length-L window at k=2q+b is the exact image of the parent interval at q of length 1+floor((b+L-1)/2). | r213-A | [CODEX] |
| Recognizer/automaton: for each fixed window length L the shift-by-binary-digit action is an exact finite automaton on full windows (state count grows with L). Eventual constancy along a binary transition is FALSE (counterexample orbit 122->223->323->423->223). | r252-A, r265-A | [CODEX] |
| Unique legal phase: every admitted factor of length >=5 has exactly one legal phase for decoding 2-letter substitution blocks (28 admitted length-5 factors, 14/14, no overlap). | r268-C | [CODEX] |
| One-circle reduction: at order n let N=2^j be least with 2n-1<=N+1; every shift is a phase on the single 16N-period circle sigma^(j+3)(12). | r369-A | [CODEX] |
| Language obstruction: every nonidentity letter map h:{1,2,3,4}->{1,2,3,4} sends every length-63 factor to a non-factor. Shows why finite checks do not cover non-admissible child words. | r129-C | [CODEX] |
| Interior unimodular pivot: for n>=128 an explicit integral congruence splits off a +-1 block of dimension 2m>n/256 (real inertia (m,m,0)); the residual has Hankel displacement rank <=10; the endpoint Schur residual at a hypothetical least zero is unchanged. | r324-C | [CODEX] |
| Strict contraction: for every n>=12, k>=0, H_n(k)=M*det B with M rational nonzero and B a rational Hankel matrix of order m<23n/24 (same nullity). Min dyadic tile length 8. | r357-C | [CODEX] |
| Admitted parent pivots: for n>=11 two adjacent admitted parents of order q+1, q=floor((n-7)/4), give an invertible block of order 2q when both parent determinants are nonzero; no common proper triangular decomposition by fixed positional filters. | r317-A | [CODEX] |
| Normalised tile differences: at every substitution depth exactly ten reachable primitive rows (including 0), nonzero entries +-2^u 3^v; at most three comparisons decide admissibility of a proposed endpoint at a given dyadic alignment. PROVED OBSTRUCTION: at orders 3*8^l+1 a forged endpoint passes every individual coefficient check (l=0: 1232122 has det 8, forged 1232123 has det 0). | r363-A | [CODEX] |
| Halving: at a hypothetical first failing order a balanced physical pivot gives an ordinary Hankel child of order ceil(n/2) with exact edit formulas, valid at poles. | r376-A | [CODEX] |
| p-adic stabilisation: at any odd prime l the cyclic core's nullity and l-adic valuation stabilise by j=t+5, t=v_2(l^2-1) (only l=3 is delicate); at the aligned 22 squares the Schur error has 3-adic valuation -2 (stated as open in 313-M for the full all-j claim). | r313-M | [CODEX] / open |
| Exact valuations on window families: for P=2^h, h>=6, m=P/16, every order n in [P-m,P] at shift 2P+m-n+1 has v_2(H)=4(1+2 floor(P/224)); at order P+m+1, shift P-m-8 (h=9,12,15,...) v_2 = that +10; at the first aligned 223 the determinant is odd for orders P-L..P. | r345-D, r348-D | [CODEX] (a few cases also checked by exact integer determinants at h=9) |
| Certified consecutive orders: for each S>=7 and least eligible height h, orders P+m/2+3..P+m+1 each have >=2 shifts where an arbitrary integer last letter preserves the valuation (m/2-1 orders per scale). | r377-D | [CODEX] |
| Least-zero structure (from MASTER_ROUTE items 1-9): at a least singular order n with d=n-1 the two extreme d-squares are invertible, the kernel has both ends nonzero and gives a unique bilateral minimal recurrence of degree d, predicting the actual last letter; the 5-point seam/pair closure (nine pairs 12 23 14 32 / seams 22 42 31 41 21). | r53-55, 690, 767 via item 1 | [CODEX] |

### A3. The r321 rank bounds (the one result with replay) 
For every k, rank of K_n(k) >= ceil(3n/5) for all n, >= ceil(7n/8) for n>=2^29, >= ceil(15n/16) for n>=2^38; and for every m>=2^39 some H_j(k)!=0 with m<=j<=floor(17m/15)+1. Mechanism: monomials in three tile contrasts ordered by the desired letter's exponent make unwanted indicators strictly upper triangular; every diagonal block is the same filtered matrix. The infinite range is by substitution plus a bounded, fully replayed parent-order premise.
Tag: [PROGRAM] for the finite certificate (r617-M replayed 28,991,324,160 residues with byte-identical output) and [REPLAYED] at Codex level (815-E referee, 817-M, 824-M). Not human-reviewed. SCOPE: rank >= 15n/16 for huge n only; rank n-1 is NOT excluded (MASTER_ROUTE item 2 says so explicitly).

### A4. Things that were tried and ruled out (do not repeat)
Single small prime nonvanishing; finitely many primes with disjoint zero sets; resultant/Bezout splitting; Kronecker-product factorisations; bounded-rank perturbation; weight vector tricks; Desnanot-Jacobi gap; simple content stripping; sign-pattern rules; eventual constancy of types along binary transitions (r252); a one-step "descent" that keeps the window admitted (not iterable). See MASTER_ROUTE.md and STATUS.md section C.

## B. What is missing: the one precise obstruction
Every route below ends at the same sentence (MASTER_ROUTE "missing and decisive"): for a hypothetical least admitted singular window of order n, one must produce a scalar quantity (degree, rank defect, or 2-adic/3-adic valuation) that is STRICTLY smaller for the parent/child window AND stays inside the admitted language, so the descent can be iterated to a contradiction. One step of descent works; the iteration leaves the admitted language or loses strictness. Periodic and 2^j-structured windows are handled (A2); a general aperiodic window has no known invariant.

## C. Candidate full-proof routes

### R1. Closed-object descent (branches A and C jointly)
Statement to prove: a boundary-corrected class X of Hankel objects, with a FINITE boundary alphabet (the ten rows +-2^u 3^v of r363, with r376 halving, r317 parent pivots, r357 contraction by factor 23/24, r324 interior pivot), is closed under the descents n -> ceil(n/2), n -> n/4, n -> 23n/24, and every member of X has nonzero determinant when its base cases do. Missing: closure of X, that is, that the corrected child of an admitted singular object is again an admitted object of X with a smaller index.
Why it would close the proof: X is finite-state at each scale, so closure gives an induction on n with base n<=131072 already checked [A1].
Known obstruction: r363's forged endpoints (3*8^l+1) pass every individual coefficient test, so any closure argument must use the joint (not coefficient-wise) endpoint; r317 shows fixed positional filters cannot decompose the window.

### R2. Admission-forced charged scalar decrease (branch E)
Statement: for every least admitted singular window, the charged scalar (sum of scalar modes from common dyadic divisors, chargeable back into the terminal length, as in 835-E/838-E) decreases strictly, or contradicts the rank bounds of A3. In MASTER_ROUTE terms: g_W / h_j inequalities (824-M, 820/822-E, 832-M: g_W >= 523d/(248W)-190/31, native bound h_{m/2}-h_m <= (m/4)^2 (...)) must be pushed from "constraints on mergers" to an actual contradiction "in the all-distinct case".
Why it would close the proof: it is exactly the missing and decisive step of B.
Known obstruction: constraints so far bound only merged-root cases; "these constraints do not exclude all distinct roots" (item 9); the g8 premise 762-E (h4 >= 11d/34) is still pending review.

### R3. Statement S: endpoint Schur-residual nonvanishing for admitted first-zero flanks (branch D)
Statement: at an admitted flank the endpoint Schur residual (or its 2-adic/3-adic exact valuation) is nonzero, via exact valuations as an explicit function of the window type for ALL window types: r313 (3-adic -2 at aligned 22), r345/r348/r377 (v_2 = 4(1+2 floor(P/224)) plus corrections), r834/837-D (flank budget a, first precision H, hit iff u(w0)<=a), 841-M explicit inverse with exact denominator D and two scaled negative residuals mod 2^(2 v_2(D)+2).
Why it would close the proof: a parity/valuation gap at the last letter separates a genuine continuation from a forged one, which is what r363 shows is the only obstruction.
Known obstruction: valuations are known on specific families (P=2^h; 223 and 22 squares), not for all types; the "second-difference congruence can reverse polarity" and "the true level is pinned by the minimum prefix sum of differences, not free to select" (item 8); nothing forces the separating digit.

### R4. Rank route (merge lead M, plus verification)
Statement: r321's rank >= ceil(15n/16) plus r357's reduction (H_n(k) = M det B with B of order < 23n/24) leave only finitely many defects; prove full rank (nullity 0) of the contracted B, e.g. by iterating r357 until the order falls below 131072 (where A1 applies) while keeping rank defect bounded.
Why it would close the proof: r357 contracts the order by a fixed factor each step, so ~log n steps reach the verified range.
Known obstruction: r321 allows rank n-1; r357 preserves nullity but bounds it only by the order, so a defect of 1 survives every step; and the contracted B is a Hankel matrix of a DIFFERENT (non-admitted) word, which the language obstruction (r129) says is not covered by finite checks. This route needs a bound "nullity of B <= c" independent of n, which is not proved.

Which is closest: R1 and R2 are the same wall seen from two sides (closure vs. strict decrease); R3 gives exact tools for the last step; R4 gives the verified base. None is close to done. I cannot honestly give a time estimate.

## D. Steering
No route is assigned to any branch: Codex decides its own route (TT, 12-15). Routes R1-R4 above are only a reading aid.

## E. Lean
Only A9 (letter doubling, first 16 terms by decide) and the build files existed in shallit9_v2/shallit9/lean; that tree was archived on 12-15 to /mnt/nas/AdminHome/Shallit9/lean_1215/lean.tar.zst (sha256 b323de81e1e0bc18ed4ec779ed6cb5b3ddfd58a3bd6ce2fe2da51733b1c79e8b). No substantive theorem above has been formalised.
