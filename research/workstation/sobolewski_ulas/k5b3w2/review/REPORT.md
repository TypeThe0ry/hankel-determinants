# Referee report: Section 11 "The shift by five in base three" (note3/sec7.tex)

Scope: Theorem `fivethree`, Proposition `Wt`, Lemmas `red53`, `hat2`, `easy53`, `intr53`, Propositions `q532`, `q530`, the final proof, and how they use earlier results (Sections 3, `sec:one` and Section 10). Earlier sections were taken as correct. I checked every step by hand, and I wrote my own scripts from the definitions. The author's checker was not run; I only looked at its list of checks.

## Verdict

**The section is correct.** Theorem `fivethree` and Proposition `Wt` are proved. Every proof step I checked is valid, and the case enumeration covers every q needed. All results from Section 10 that are stated for b >= 4 hold in the cases b=3, k=2 and mu=1 where they are used.

I found four local errors: three intermediate equalities written wrongly, and one wrong numerical value. Each is followed by, or used only through, a correct expression, so no conclusion is affected. There is one small gap in the case enumeration and a few minor points. My exact and modular computations agree with every claim of the section (details at the end).

## Errors (false as written; all harmless typos)

1. **sec7.tex line 103 (degenerate cases, q=0):** "$\det H^{(5)}_1=5$" is wrong. $\det H^{(5)}_1=s_3(5)=3$, because $5=12_3$. The value is still nonzero, so the argument stands. (The formula $s_b(k)=k$ of Section 10 needs $k<b$.) Replace 5 by 3.

2. **Line 157, proof of Prop. `q530`(i):** "$|\hat T_{3u+1}|/|\hat T_{3u}|=|\Phi_u|/|D_uT_u|=c|D_{u+1}||r+1|$" is missing a factor $1/|D_u|$. Since $\Phi_u=cD_{u+1}T_u(r+1)$, the correct value is $|\Phi_u|/|D_uT_u|=c\,|\delta|\,|r+1|=c|D_{u+1}||r+1|/|D_u|$. The next expression, $|\hat r|=K|D_uD_{u+1}||r+1|/G_u^2=K|r+1|/|\Delta|$, is correct and is what follows from the corrected ratio. Numerically: at u=6 the true ratio is 11/2, while the printed formula gives 22. At u=2 the two agree only because $|D_2|=1$.

3. **Line 157, end of (i):** "Writing $D_u/G_u=g/(g^2D_u)$" is wrong: $g/(g^2D_u)=1/G_u$. The intended identity is $D_u/G_u=1/g=g/g^2$. With it, the product $\frac{D_u}{G_u}\cdot\frac{(\gamma_u+gT_u)D_u}{\Phi_u}$ has the sign of $(g\gamma_uT_u+g^2T_u^2)/(D_uD_{u+1}(r+1))$. The displayed expression (with $D_uD_{u+1}$) and the conclusion "sign of $-(\omega+g^2T_u^2)\delta(r+1)>0$" are correct. Taken literally, the printed identity would lose the factor $D_u$.

4. **Line 161, proof of Prop. `q530`(ii):** "$|\hat T_{3u+2}|/|\hat T_{3u+1}|=c|D_{u+1}T_{u+1}|/|\Phi_u|=|\delta r|/|r+1|$" is missing the factor $c$. Since $T_{u+1}=c\delta rT_u$, the correct value is $c|\delta r|/|r+1|$. The next expression, $|\hat r|=G_u^2|\delta r|/(D_{u+1}^2K'|r+1|)$, again matches the corrected value: the $c$ cancels against the $c$ in the denominator of $\hat r$. Numerically: at u=2 the true ratio is 8/3, while the printed formula gives 4/3.

## Gaps (true but under-justified), with suggested wording

G1. **Case enumeration for $\rho=1$ (lines 103–105).** The two degenerate cases ("$q\in\cD+1$ but $q\notin\cD\cup(\cD-1)\cup(\cD-2)$" and "$q\in\cD-2$ but $q\notin\cD\cup(\cD\pm1)$") and the list of remaining q together cover all needed q only if $(\cD+1)\cap(\cD-2)=\emptyset$. Otherwise such a q would be excluded from both degenerate cases and is not of the forms $3u+2$, $3u$ or $3u+1$ with $u\in\cD$. The fact is true: if $m$ and $m+3$ were both in $\cD_3$, then $m=3v+s$ and $m+3=3(v+1)+s$ with $v,v+1\in\cD$, which is impossible. But the text does not say it. Suggested addition after "The remaining $q$ are ...":
> "(Note that $(\cD+1)\cap(\cD-2)=\emptyset$, since $m,m+3\in\cD$ would force two consecutive elements $v,v+1$ of $\cD$; so every $q\in(\cD+1)\cup(\cD-2)$ that is not degenerate lies in $\cD\cup(\cD-1)$. Moreover $(\cD-1)\cap(\cD+1)=\{3u+1:u\in\cD\}$, $\cD\cap 3\mathbb Z=3\cD$, $\cD\setminus3\mathbb Z=3\cD+2$, and $(\cD-1)\setminus(\cD+1)=3(\cD-1)+2$.)"

  My own enumeration agrees with the paper's for every q up to 81. These are all the needed q with $3q+1\le245$: the classes are deg1, deg2, `q532`, `q530`, q=0 and q=1, with no q left over.

G2. **Intrinsic quantities (line 122).** The paragraph is very compressed. A sentence like the following would make the use of Lemma `intr53`(a) transparent:
> "The row operations of Lemma `smallred` are $F=I-E$, where $E$ has a $1$ at (index $3i'+r$, index $3i'+r-1$) for $r=1,2$. So $F\one=\hat e$, and $Fe_l=e_l-e_{l+1}$ if $l+1$ exists and lies in class $(l\bmod3)+1\le2$, and $Fe_l=e_l$ otherwise; in particular $Fe_l=e_l$ for the last index $l$."

  The reference to the operations of Lemma `red53` in that paragraph is unnecessary. The intrinsic computations use only the operations of the proof of `hat2` (for $H^{(2)}$) and the sorting of $W^{(1)}$.

G3. **Reuse of Section 10 for b=3 (proof of `hat2`, line 84).** The claim that Lemma `smallred` applies to b=3, k=2 is right, but it rests on more than "$|B|\ge2$ is not used". The following must also be checked: the range $k\le x\le 3b-3$ of the difference formula; $u+k\le 2b-2$ for $r=0<u$; and $m+2\le r+u\le b+m-1$ for $r\in A\setminus\{0\}$, $u\in B$, which here is $3\le3\le3$. All of these hold. Suggest adding them in one clause. The other reuses are fine as written: Lemma `Kmu` has no restriction on b in its proof, and Lemma `G1` is stated for b >= 3. The identity and inequality of (`Pmpos`) for mu=1, b=3 are justified in the text: they need only Kmu(A) and Propositions `inv` and `Tset`. In all three places I checked the derivation by hand and the result exactly by computer.

## Minor issues

- Line 39: "vanishes identically if $D_q=0$ (as $b-1\ge2$)". The condition needed is only $b-1\ge1$, so the parenthesis is superfluous.
- Lemma `intr53`(a): the hypothesis $\det F=\pm1$ is not needed.
- Line 157: "$|\hat r|\ge\frac12\cdot3\cdot3>1$" and "$|\hat r|\ge1\cdot\frac73\cdot3$" are in fact strict, since $|\Delta|<\frac13$ and $K>\frac73$. This is harmless.
- Line 6 and the theorem statement: the list of nonsingular orders 0..10, 13..28, 49.. is correct. Up to 82 they are 0..10, 13..28, 49..64, 67..82.
- The paragraph "Use of AI tools" in main.tex does not yet mention Section 11 or its reading by a referee. Also, the reading "check_shift5_b3.py ... Theorem `fivethree` for $n<400$ (determinants modulo $2^{61}-1$)" checks nonvanishing only. The vanishing direction is Theorem `zerohalf`, so this is fine, but the description could say so.

## Hand checks: what was verified (summary)

- **Reduction proof:** I checked the equivalence of the window condition with Conjecture `rule` for k=5, b=3 (for l=1 the interval is empty; for l>=2, $Y'=Y$). I also checked the use of `zerohalf` and [F2, Lemma 2.3].
- **Prop. `Wt`:** I checked the carries ($r+r'+t+1<3b$) and the block structure, with pairs $\{r,b-1-t-r\}$ (blocks W) and $\{r,2b-1-t-r\}$ (blocks $W^{(1)}$). I checked the counts of unequal pairs $\min(\rho,b-t-\rho)^+$ and $\min(\rho-b+t,b-\rho)^+$, and the class sizes and factors in all six formulas. Coinciding residues ($t=b-2$, $t=2$) give the same formulas. I also checked "D=0 implies S=0", the nonvanishing list, $0\le\sigma^{(t)}\le1$, and the b=3, t=2 window claim.
- **Lemma `red53`:** I checked the difference formula for x'=3, 6, 9, the blocks after the row and column operations, the Schur/`tools`(i) step with $\det(-cW^{(2)})$ and $\one^T\adj(-cW^{(2)})\one$, and the transfer of Lemma `Kmu` under $(H^{(1)},W,\Sigma)\to(H^{(2)},W^{(1)},H^{(1)})$, using $H^{(1)}=H^{(2)}-3U+cW^{(1)}$. The formulas (r530)–(r532) and $\hat\lambda$ follow.
- **Lemma `hat2`:** I checked the reuse of `smallred` with m=1 (see G3), the formulas for $E_A$, the three formulas for $\hat\theta$, the zero set $\cD\cup(\cD\pm1)$ (including the residue equivalences), positivity, $\hat\theta_1=2$, and the (`Pmpos`) identity with mu=1.
- **Lemma `easy53`:** I checked that $\hat\lambda\ge\frac12$, and the index bookkeeping for $3q+2$ (including q=0).
- **(Phat) and (Phatpos):** I re-derived both, with $\hat\Delta=\hat g^2/\hat\delta=\sigma^{(1)}_{q+1}-\sigma^{(1)}_q$ and $2\hat\omega/(c\hat\delta\hat T_q^2)=\hat\omega/(\hat\delta\hat T_q^2)$.
- **Lemma `intr53`(b),(c):** I checked both identities.
- **Prop. `q532`:** I re-derived every line:
  - $\nu^2=\varrho a$ and the valuation magnitudes;
  - the Sherman–Morrison entries $\varrho(1+\tau)/(1+\tau')$ and $\nu/(1+\tau')$;
  - $\hat\delta$, $\hat g^2$, $\hat\beta=-a/2$ and $\hat T_q/\hat T_{q+1}=-\varrho/2$;
  - the solution of $Xz=\hat e$ ($\kappa'=1/\hat\theta_{q+1}$) and the sign of $\hat\omega$;
  - the final algebra, which gives $\hat\theta_q+x-1-\tau/2=\theta_p+x-\frac32\sigma_p$;
  - $\sigma^{(2)}_q=1$.
- **Prop. `q530`:** I re-derived everything:
  - $\hat\beta$ in both cases, with signs;
  - the cofactor and Lemma `pair` computations giving $[\,(W^{(1)}_{3u+1})^{-1}]_{ll}=D_u^2K/G_u^2$ and the last entry $D_u/G_u$;
  - $[\,(W^{(1)}_{3u+2})^{-1}]_{ll}=-v^2/K'$ and the last entry $v/K'$;
  - $|\hat r|$ and its bounds (apart from typos 2 and 4);
  - the Schur complements $S_A$ and $S$, $\one^T\adj(S_A)e=\gamma_u+gT_u$, and the block $-\bigl(\frac1c(W^{-1}\one)\one^T-I\bigr)S^{-1}$;
  - the two sign computations for $\hat\omega$, apart from typo 3. In (ii) the sign is that of $-(\omega-g^2rT_u^2)/r>0$.
  - The consequence and $\hat\lambda\ge\frac12$ at $t_q$.
- **Final proof:** for each residue I enumerated which elements of the window can lie in $\cD_3$ (residues 0 and 2 only). The resulting conditions on q and p are as stated.

## Computations (own scripts; all in this directory)

All scripts are written from the definitions $s_3$, $\nu_b$, $W^{(t)}=[1+\nu_b(i+j+t+1)]$ and $H^{(k)}=[s_b(i+j+k)]$. They use $S=\det(A+U)-\det A$ and bordered determinants $\det[A_{(n+1)\times n}\mid\one]$. They use exact fmpz determinants, fmpq solves for entries of inverses, and nmod ranks.

| script | what | result |
|---|---|---|
| `wt_ref.py` → `wt_ref.log` | Prop. `Wt`, all formulas (both coefficients of the c-polynomial, consistent sign), coinciding residues, zero set, D=0 ⇒ S=0, 0<=sigma<=1, b=3 t=2 window, and the remark "t<=3 ⇒ window rule". Bases b=3,…,8, t=1,…,b-1, n<=120/90/80/70/60/50. Also b=5: $D^{(4)}_3=0$. | 0 failures; the t<=3 window rule held everywhere; $D^{(4)}_3=0$ confirmed |
| `wt_b3_big.py` → `wt_b3_245.log` | Prop. `Wt` for b=3, t=2, n<243 | 0 failures |
| `b3_ref.py N` → `b3_ref_90.log`, `b3_ref_175.log`, `b3_ref_245.log` | b=3, exact, all sequences up to order N=245 | **TOTAL FAILS 0** |
| `hat2a_pow.py` → `hat2a_pow.log` | Lemma `hat2`(a) with the exact powers $c^{2p}$, $c^{2p+1}$, n<242 | 0 failures |
| `thm_modp.py 800` → `thm_modp_800.log` | Theorem `fivethree`, nonsingularity **and corank**, for all 1<=n<=800, from ranks of $H^{(5)}_n$ mod $2^{61}-1$ and mod $10^9+7$ (max of the two) | 0 mismatches; the rank is full at every predicted nonsingular order, and the corank equals the distance to the nearest nonsingular order everywhere (e.g. n=800: corank 70) |

What `b3_ref.py 245` checks:
- **Theorem `fivethree`:** exact, for n<=245, and the list of nonsingular orders; $\det H^{(5)}_1=3$.
- **Lemma `red53`:** built $M(x)$ explicitly for n<=75 and checked degree one, $\det H^{(5)}_n=(-c)^{n_2}(D^{(2)}\det M(2)+S^{(2)}E/c)$, and the "Moreover" formulas exactly, with the powers $c^p$.
- **(r530)–(r532):** checked against the sequences for n<245, up to $\pm$ a power of 2.
- **Lemma `hat2`:** the zero set and positivity of $\hat\theta$, all three formulas for $\hat\theta$ exactly, and the inequality for $3p+1$.
- **Recall of Theorem `twothm`:** checked.
- **Orders $3q+1$**, for every needed q<=81:
  - $D^{(2)}_q\ne0$ and $\hat P_q(t_q)\ne0$;
  - the classification into deg1, deg2, `q532`, `q530`, q=0 and q=1, with none uncovered;
  - the degenerate identities $\hat P_q=D^{(1)}_q\hat h_{q+1}$ and $c D^{(1)}_{q+1}\hat h_q$, with their vanishing ingredients;
  - $\hat P_1(t_1)/\hat\Phi_1=11/4$ ($t_1=9/4$, $\det H^{(5)}_4=88$);
  - (Phat) and (Phatpos) exactly at three values of x, $\hat\Delta=\sigma^{(1)}_{q+1}-\sigma^{(1)}_q$, $\hat\gamma_q^2=\hat T_q\hat T_{q+1}\hat\beta$, and Lemma `intr53`(c).
- **Prop. `q532`** (u in $\cD\cup(\cD-1)$, u<=80; 29 values):
  - $\nu^2=\varrho a$ and the sign of $a$;
  - $|D^{(1)}_q|$, $|D^{(1)}_{q+1}|$, $\sigma^{(1)}_q$ and $|G^{(1)}_q|$;
  - the last row and column entries of $(W^{(1)}_{3p})^{-1}$, computed by direct solves;
  - $\hat\delta$, $\hat g^2$, $\hat\beta=-a/2$ and $\hat T_q/\hat T_{q+1}=-\varrho/2$ (with sign);
  - the last entry of $(H^{(2)}_{q+1})^{-1}\one$ (direct solve) $=\nu/(c\hat\theta_{q+1})$;
  - $\hat\omega<0$, $\hat g\hat\gamma_q/\hat T_{q+1}=a/(2(1+\tau))$ and $\sigma^{(2)}_q=1$;
  - both stated closed forms.
- **Prop. `q530`** (u in $\cD$, 1<=u<=80; 15 values):
  - the sign of $B_u$, and $\hat\theta_{3u+1}$, $\hat\theta_{3u+2}$;
  - in (i) and (ii): $\hat\delta$, $\hat r$ with its range, the signs of $\hat\beta$ and $\hat\omega$, the valuation magnitudes, and the inverse entries of $W^{(1)}$ and $H^{(2)}$ (direct solves) against the stated formulas, including $\det S=T_{u+1}\hat\theta_{3u+2}$;
  - the ratios $|\hat T_{3u+1}/\hat T_{3u}|=2|\delta||r+1|$ and $|\hat T_{3u+2}/\hat T_{3u+1}|=2|\delta r|/|r+1|$. These establish typos 2 and 4; the log prints the printed and the correct values side by side.
  - the consequence $\hat P_q(t_q)/\hat\Phi_q>\hat\lambda+\hat\theta_{q+1}$ with $\hat\lambda\ge\frac12$.

Files: `/data/projects/math/sobolewski_ulas/k5b3w2/review/{common.py, wt_ref.py, wt_b3_big.py, b3_ref.py, hat2a_pow.py, thm_modp.py}` and their logs. The `seq_b3_*.pkl` files are local caches of the exact sequences, written by `b3_ref.py`.
