# Referee report: Section "Shifts smaller than the base" (sec6.tex, Theorem smallk)

## 1. Verdict

**Theorem smallk is proved.** I checked every step of sec6.tex against the cited results of main.tex (tools, jac, pair, valsign, corner, rec, inv, Tset incl. the Positivity paragraph, Theorem one, Prop two, Theorem shiftW, Prop W1sys, Conjecture rule, Lemma intervals, Theorem zerohalf). I found no false statement and no invalid step. The case enumeration near elements of D is complete. All class sizes are right. Every Schur complement is taken with respect to a block that is invertible under the stated hypotheses. Where D_{q-1} may vanish (P2), the argument correctly uses Lemma Kmu(A) as a polynomial identity. The cited results give exactly what is used. My own computations, built differently from the author's checker, agree with every lemma and with the theorem in ranges well beyond the checker's (Section 5).

## 2. Errors (false statements / invalid steps)

None found.

## 3. Gaps (true, but the justification is thin)

1. **Lemma smallequiv, converse, case Y'>Y.** The proof writes `ϱ+k−b=ϱ'` without saying why Y'−Y=1. Suggested addition: "since k<b and ϱ'−ϱ ≥ 5−b, we get (Y'−Y)b = k−(ϱ'−ϱ) < 2b, so Y'=Y+1 and ϱ'=ϱ+k−b."
2. **Second step (before Lemma cycle).** The pivot block −cW_{p_r} sits in row class r and **column** class m−r. Unless r=m−r, this is an off-diagonal position, so "removes the classes r and m−r" is imprecise, and the factor holds only up to sign. Suggested wording: "removes row class r and column class m−r and multiplies the determinant by ±(−c)^{p_r}D_{p_r}; after the steps for all r=1,…,m−1, all row and column classes 1,…,m−1 are removed." It should also say why the steps can be done one after another: each Schur complement changes only row class 0 in column classes 0 and m. So column class r still meets only row classes m−r and 0 when its own turn comes.
3. **Lemma G1, structure paragraph.** "the blocks on the b pairs of classes {r,b−2−r} (0≤r≤b−2) and {b−1}": these are b−1 pairs plus {b−1}, i.e. b blocks. The pairing is between row class r and column class b−2−r; the matrix is not symmetric. The claim that exactly one block is non-square needs one more sentence: "the row excesses (rows − columns) of the b blocks add up to 1; if none is negative, exactly one equals 1."
4. **Lemma cycle.** The header "Let q≥1 and D_q≠0" plays no role in (P0), which is about p with D_p≠0. Suggest moving the hypothesis into (P1) and (P2).
5. **Proof of Theorem smallk, j=k+1, m=1, q=1.** Here n=b(q−1)=0, which the hypothesis n≥1 excludes. The text says "q−1∈D, q−1≥1" without noting this. Add "(n=0 if q=1, excluded)", parallel to "(or n=1 if q=1)" in the m=2 case.
6. **Proof of Theorem smallk, j=k, q∈D.** The claim q−1∉D∪(D+1) uses that q−2 and q are not both in D. This is the remark "q−1,q+1 not both in D" applied to q−1, which needs b≥4 and q−1≥1 (true since q≥b−1). One clause would make this explicit.
7. **Lemma Kmu proof.** "we may assume that the relevant determinants are not zero" refers to the generic-matrix argument of Lemma corner. It would help to say once that G_q and γ_q are defined through (jac) in the generic setting, so that both sides of (A) are polynomials. This is what makes the use in (P2) with D_{q−1}=0 legitimate. I verified (A) exactly, sign included, at orders with D_q=0 (Section 5).

## 4. Minor issues

- **Typesetting, Lemma cycle (PDF Lemma 10.7).** There is no line break before (P1), so "(P1) If n_0=q+1 …" runs on after "where λ=…". There is also a stray `\\` after (P2), just before `\end{lemma}`.
- **Lemma Kmu definition.** "For μ∈{1,…,b−1}, a number t and p≥1 let K^μ_t(n_0,n')": the "p≥1" is stray, since p does not occur in the definition.
- **Remark smallrem, first sentence.** It is vacuous as written. Under D_q≠0 we have q∈D∪(D+1), so T_q≠0 (Tset), D^{(1)}_q≠0 and G^{(1)}_{q−1}≠0. The stated criterion "T_q=0 or q∉D∪(D+1)" therefore never holds, and the formula only shows that det H^{(k)}_{bq−1}≠0. Rephrase or drop. The second claim (corank of L at least 2 for 2≤j≤k−3) is correct: I found det L = 1ᵀadj(L)1 = 0 at all such orders tested.
- **Theorem proof, opening paragraph.** "Since b≥4, the numbers q−1 and q+1 are not in D when q∈D": b≥3 suffices for this part. b≥4 is needed only for "not both in D".
- **(lampos).** "because m≤b−3" is more than needed: m≤2c−1 suffices. Harmless.
- **Notation clashes with the rest of the note.** m is the shift complement here, but also an order in Lemma tools(iii) and Lemma corner(B). τ_{p,p'} clashes with τ_q (intro) and τ (Lemma corner). B is a set of classes here and a matrix in Lemma pair. c=b−1 here, but c is a variable in D^{(1)}_n(c) in Section 3. Consider renaming m (e.g. to κ) or adding a sentence.
- **Section introduction.** It lists the results used (shiftW, one, Section sec:one, G1). The proof also uses Theorem zerohalf, Lemma intervals, Prop two, [F2, Lemma 2.3] and the F2 facts on D_n, G_n, σ_n. Not wrong, since Prop two is in Section sec:one, but worth completing.
- **Supplement description in main.tex.** "n up to between 110 and 130": the checker uses n<110 … n<130. Its docstring item (d) says Lemma cycle and Kmu are checked, but there is no separate code for them; they are covered only through Prop smallform.

## 5. Independent computations (all in /data/projects/math/sobolewski_ulas/k5/review_small/)

All runs use exact python-flint arithmetic unless stated. No failures in any run.

- **rev_blocks.py** (log rev_blocks.log, about 50 s). M_A(x) and L are built directly from their block definitions, not from the checker's code.
  - Bases and ranges: b∈{4,5,6,7,8,9,10,13}, all 3≤k<b, **every** order n<200 (b=4,5), n<160 (b=6,7), n<130 (b=8), n<120 (b=9,10) and n<110 (b=13). The checker covered only n<6b.
  - Lemma smallred: det H^{(k)}_n = det L·det M_A(k) − 1ᵀadj(L)1·[x]det M_A holds in all 5 000+ cases.
  - Lemma chain (i): det L up to sign, and **1ᵀL⁻¹1 = −k(k−1)σ^{(1)}_p/(2c) exactly**.
  - Lemma chain (ii) and (iii): det L=0, and 1ᵀadj(L)1 matches the formula up to sign, wherever the class pattern occurs.
  - At all other class patterns: det L = 1ᵀadj(L)1 = 0.
  - Lemma cycle (P0), (P1), (P2): checked as polynomial identities in x, with one common sign for both coefficients. This includes **(P2) at 35 orders with D_{q−1}=0**.
  - Lemma Kmu (A) and (B): checked **exactly, sign included**, for all μ=1,…,b−1, t∈{0,1,3} and q<30 (b=4,5) … q<10 (b=13). This includes all q with D_q=0, about 5 500 cases.
- **rev_theorem.py** (log rev_theorem.log, 66 s). Theorem smallk against the predicted zero set (n, n+k∈G_l), all 3≤k<b. Determinants are taken modulo two 61/62-bit primes; a nonzero residue proves the determinant nonzero, and the predicted zeros are proved by Theorem zerohalf.
  - Ranges: b=4, n<330 (beyond 255, 256 ∈ D, D+1); b=5, n<320; b=6, n<260; b=7, n<240; b=8, n<200; b=11, n<160.
  - Result: 0 mismatches in 5 007 orders.
- **rev_pmpos.py** (log rev_pmpos.log). For every q∈D with q<70 (b=4), q<130 (b=5), q<40 (b=6), q<55 (b=7) and q<70 (b=8), and all k:
  - the identity for P^m_q(t)/Φ_q holds;
  - the four sign facts hold (θ_q−θ_{q+1}, Δ_q, ω_q/δ_q, r_q+1 relative to ε);
  - λ≥0 and P/Φ > λ+θ_{q+1} > 0, both for the t of Prop smallform(5) (j=−1) and for the t used for j=k at q+1.
  - In total 114 cases, including q=48,51,60,63 (b=4) and q=100,…,124 (b=5), which lie beyond the checker's range.
- I also read the author's checker and log: all checks pass (b≤12, q up to 11–49, n<110–130). The PDF compiles with no undefined references.
