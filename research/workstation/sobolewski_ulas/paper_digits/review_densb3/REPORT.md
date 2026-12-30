# Referee report: Section 10, subsection "The digit b-3 in bases 6 and 8" (Theorem thm:densb3, Lemma intb3)

Scope: main.tex lines 820-883, plus what they rely on: Theorem thm:red, Prop. prop:H, eq. (state41) / Lemma window41,
Theorem thm:bminus3 and Conjecture conj:bminus3. main.tex and the supplement were not modified.

## Verdict
Theorem thm:densb3 is correct; both statements follow. Every number in the subsection was recomputed
independently and agrees: the x-maps, the increments, the factor lists, the interval images, the pair-equality
polynomials, C(Pi_0), C_0(Pi_1), c*, and Delta for b=6 and b=8.
The one real error is that the last claim of Lemma intb3 is **false as stated** for q a power of b. The proof of
the theorem never uses that case, so the theorem is unaffected. The rest are exposition issues.

## Independent computations (this directory)
* `actual_dets.py` (log `actual_dets.log`): computes delta_n, tau_n, det H_n and S_n from the matrices themselves,
  modulo two primes near 2^31 (Gaussian elimination; tau = det(D+U)-det D and S = det(H+U)-det H), for n<=230 (b=6)
  and n<=280 (b=8). Results:
  - The tau_{bq+rho} and C_rho polynomials of recursions_dens.log, together with A := tau*x_new and
    E := -increment*C (built from the maps and increments **as printed in main.tex**), satisfy
    delta_n = eps A, tau_n = eps B, (det H_n, S_n) = eps'(C det H_{n0} - E S_{n0}, C S_{n0}) for every n in range,
    with consistent signs: 0 mismatches. This is the first comparison of the b=6,8 tables with actual determinants;
    the paper states such a comparison only for b<=5.
  - The paper's x-maps, iterated from x_0=inf and x_1=0, agree with delta_k/tau_k at every k where tau_k != 0.
    They disagree only where tau_k = 0 = delta_k, which happens exactly on the leading-digit-1 blocks (b=6), resp. the
    leading-digit-1,2,3 blocks (b=8), and at k=2,3 for b=8.
  - Recomputing theta_n from the paper's increments matches det H_n / S_n for all n in range with leading digit of
    n-1 >= l. The actual singular m are {2,4,13} for b=6, and 4,6,33,35,36,51,52,267,268 for b=8, as conjectured.
* `lemma_checks.py` (log `lemma_checks.log`), exact sympy:
  - Every irreducible factor of every tau_{bq+rho} and C_rho is Omega or a form from the paper's list, on the
    stated side ((d0,t0) for rho<=b/2, plus C_0 and C_1; otherwise (d1,t1)).
  - None of the listed f has a rational root or a root in I. The real roots are exactly as stated.
  - x/b, phi_1, phi_2 (and phi_3 for b=8) have no pole and no critical point in I. The exact endpoint images are
    [-4/13,-876/11771], [-8/33,-24/385] (b=6) and [-156700/2315111,-35900/1129647], [-235/3641,-305/10127],
    [5/77,5/73] (b=8), all inside I. The decimals in the paper are rounded outward, which is correct.
  - Pair equations: the numerators are exactly (x-2)(x^2-x+1)(x^2+3x+3), (3x^2+1)^2 and -(x-4)^2 (b=6), and
    (x-2)(x^2+2x+2)(x^4+2x^2-4x+2), (x+1)^2(x^3+3x^2-3x+1)^2, 36(x-1)^2 and -1 (b=8). None has a root in I.
  - C_rho(Pi_0) = -1,4,1 for rho=3,4,5 (b=6) and -1,6,1 for rho=5,6,7 (b=8). C_0 at (d0,t0)=(0,1) is -6, resp. 8.
  - c* = (1/6,-24/385), resp. (0,1/15). Delta = -22642271/880517924 (b=6, exact) and -1/6 (b=8).
* `recursion_scan.py` (log `recursion_scan.log`): my own exact Fraction implementation of the printed maps and
  increments (no supplement code). For all n<=47000 (b=6) and n<=40000 (b=8) with leading digit of n-1 >= l:
  x stays in I, x_q != x_{q+1} along the chains, no C_rho vanishes, and the zero set equals the conjectured one
  (3, resp. 163 orders). The window difference equals Delta in 40 random orders per base: 0 errors.
* The correspondence between n and the digits of m=n-1 was checked by hand: m = b m' + e gives (rho,q) = (e+1,m')
  for e<=b-2 and (0,m'+1) for e=b-1, so n0-1 = m'. Under it, the transitions and increments of the window
  computations (T_e, iota_e) follow from the table. For example, for b=6, e=0 goes (u,v) -> (u/6, phi_1(u)) with
  increment g_A(u). This reproduces the two sums in the displayed formula for Delta.

## Findings

### 1. Lemma intb3 is false for q = b^j (moderate as a statement; harmless for the theorem)
R contains the powers of b, including 1 = b^0, as the proof's "x_k = x_1/b^j" shows. The claim
"x_q != x_{q+1} (with tau_{q+1} != 0)" fails for every power:
* q=1: for b=6, x_1 = x_2 = 0. For b=8, delta_2 = tau_2 = 0, so x_2 is undefined.
* q=b^j with j>=1: tau_{b^j+1} = delta_{b^j+1} = 0. Verified for 7, 37, 217 (b=6) and 9, 65 (b=8). The reason:
  tau_{bq+1} has the factor Omega(Pi_q), and Omega(Pi_{b^{j-1}}) = delta_{b^{j-1}+1} tau_{b^{j-1}} = 0, because
  D is singular on the whole leading-digit-1 block.

So in the proof, the pair (x_k, x_{k+1}) = (u/b, phi_1(u)) is wrong for k = b^j: x_{k+1} is 0/0, not phi_1(0).
The proof of Theorem thm:densb3 only needs Omega(Pi_q) != 0 for q with leading digit >= l, which is the
q = m' case. When q = m'+1 is a power of b, only rho = 0 occurs, and C_0 and the T-maps involve (d0,t0) of q
alone. The remaining parts of the lemma are correct: tau_q != 0 and x_q in I for all q in R, and the pair claim
for q with leading digit >= l. Those q satisfy q+1 in R, and the pair is formed from x_{q'}, x_{q'+1} with
q' = floor(q/b), which again has leading digit >= l.
*Fix:* state the last clause only for q with leading digit >= l, and in the theorem's proof say that
C_0(Pi_{m'+1}) depends only on (delta,tau)_{m'+1}. Making the induction explicit would also help: S(k) is
"tau_k != 0 and x_k in I", and the pair claim follows afterwards.

### 2. Stale remark (minor, exposition)
The remark after the proof of thm:dens41 still says that for a=b-3, b in {6,8}, "a proof along these lines would
first have to control the degenerate states". The next subsection does exactly such a proof. It avoids the
degenerate states by restricting to leading digit >= l, where all prefixes stay in R. The remark should be
rewritten to match.

### 3. Correspondence n <-> digits not restated for general b (minor)
Eq. (state41) and the rule "(rho,q) = (e+1,m') for e<=2, (0,m'+1) for e=3" are written for b=4 only. The proof
of thm:densb3 says (state41) holds "with the maps of the table" but never gives iota_e and T_e for b=6,8.
Suggest stating the general rule (e<=b-2 versus e=b-1), or a small table of iota_e and T_e. It is correct as
checked above.

### 4. "up to sign" in the factor list (minor)
tau_{bq+rho} and C_rho also carry integer constants (6, -8, -6, 6, ...), so "up to a nonzero constant" is the
correct phrase. "None of these f has a rational zero" is true but not needed: the argument only uses that there
is no zero in I.

### 5. Deduction of the second statement (minor, wording)
The argument is correct: thm:bminus3 gives S ⊆ Z, and every m with leading digit < l, as well as m=0, lies in S.
For b=6 that is leading digit 1 = b-5; for b=8 it is leading digit in {1,2,3} = {1,...,b-5}. Hence
Z \ S ⊆ {singular orders with leading digit >= l}. The printed sentence instead says the smaller-leading-digit
orders "are all singular", which is not the property needed: what matters is that they are described in the
conjecture.

### 6. Notation (cosmetic)
The closing paragraph gives "m in {2,4,13}" in decimal, while Conjecture conj:bminus3 gives {2,4,21} in base 6.
Say "13 = (21)_6". Theorem densb3 (Section 10) also refers forward to Theorem bminus3 and the Conjecture in
Section 11. There is no circularity, but a pointer would help.

### 7. Verification and supplement documentation (minor)
* The proof of thm:densb3, like that of thm:dens41, rests on the computer-derived polynomial tables (exact
  interpolation in dens_tables.py). The "Verification" section lists none of the Section 10 programs
  (check_dens41.py, recursions_dens.py, dens_tables.py, check_dens_bminus3.py). Its closing sentence on which
  proofs are by hand should mention that Section 10 depends on these tables.
* README.txt has no entries for recursions_dens.py, dens_tables.py or check_dens_bminus3.py. These programs, and
  check_digit_bminus3.py, need python-flint, which is not installed in the default python3 on this machine. The
  README does list the requirement.
* I recommend adding a comparison of the b=6,8 tables with the actual determinants, as `actual_dets.py` here does,
  and saying so in the text, as is done for (4,1).

### Items checked and found correct (no action)
* Invariance of I and the absence of poles and critical points in I.
* Seeds x_0=inf, x_1=0, from d(0)=0 since a != 1.
* The one-digit values (x_2..x_6) = (0,1/6,-1/10,-1/9,0) and (x_4..x_8) = (0,1/15,-1/21,-1/20,0), and
  tau_k != 0 there.
* The powers: x_{b^j} = 0 and tau_{b^j} != 0.
* "q, q+1 in R" for non-power k with leading digit >= l.
* The pair list is complete, all ten cases, including (0,phi_3(v)) and (1/6,phi_2(v)).
* The pair-equality reductions.
* C never vanishes along the chains, including at q=0 and at C_0(Pi_1).
* The reset words and the values of c*.
* Delta for both bases.
* The probabilistic part: windows of 5 digits, activity probability 2b^{-5}, the leading digit restricted to
  {l,...,b-1}, and the summation over M.
* Every order with leading digit < l is covered by Conjecture conj:bminus3 for b=6,8.
