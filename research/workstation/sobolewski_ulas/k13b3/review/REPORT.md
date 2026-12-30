# Referee report: note3/sec8.tex, subsection "The shifts by thirteen, fourteen and fifteen"
(Lemma H5, Lemma W5, Theorem thirteen)

## Verdict

**Correct.** I found no false statement and no invalid step. Every displayed identity, zero set, sign and bound that I checked holds. My own exact computations confirm them, and so do symbolic re-derivations of the closed formulas. The issues below are minor: one wrong block position in a proof, one vague phrase about a sign, and one incomplete list of hypotheses. None of them affects any result.

## Errors

None of substance.

1. **Lemma W5, proof (bordered determinants), wrong block position.** The text says the non-square block is "$W^{(2)}_{(q+1)\times q}$ in position $(1,2)$ for $3q+1$ and in position $(2,1)$ for $3q+2$".
   - For $n=3q+2$ the rows ($i\le n$) have class sizes $(q+1,q+1,q+1)$ and the columns have $(q+1,q+1,q)$.
   - So the $(q+1)\times q$ block is in row class 1 and column class 2, which is position $(1,2)$, as for $3q+1$.
   - The block in position $(2,1)$ is the square block $W^{(2)}_{q+1}$, and that block gives the factor $D^{(2)}_{q+1}$.
   - The paper uses the (row, column) convention elsewhere, e.g. "$(0,1)$" in the proof of Lemma W4.
   - The formula $G^{(5)}_{3q+2}=\pm D^{(1)}_{q+1}D^{(2)}_{q+1}G^{(2)}_q$ is correct (verified).
   - *Fix:* replace "in position $(2,1)$ for $3q+2$" with "in position $(1,2)$ for $3q+1$ and $3q+2$ (the square partner being $W^{(2)}_q$, resp. $W^{(2)}_{q+1}$)".

## Gaps in justification and imprecise wording

2. **Lemma H5(d), proof: the sign of the last entry.** The text says "the last entry of $z$ is then $\pm\gamma^{(5)}_{N-1}/h^{(5)}_N$, with the same sign convention as in the proof of Lemma H4(d)".
   - (d) is stated as exact signed identities, and those signs matter later: $W'=\ell\gamma^{(5)}_q/T^{(5)}_q$ enters the $P/\Phi$ formulas linearly.
   - The "±" is therefore misleading. By Lemma tools(iii), $\gamma_{N-1}=\one^T\adj(H_N)e_{N-1}$, so the last entry of $H_N^{-1}\one$ is exactly $+\gamma^{(5)}_{N-1}/h^{(5)}_N$. The proof of H4(d) also uses it without a sign.
   - I verified all three formulas of (d) as exact equalities, signs included.
   - *Fix:* "the last entry of $z$ is $\gamma^{(5)}_{N-1}/h^{(5)}_N$ (Lemma tools(iii))".
3. **Theorem thirteen, hypotheses of the displayed formula for $P^{(5,\mu)}_q/\Phi^{(5)}_q$.** The text says the formula holds "when $D^{(4)}_qT^{(5)}_q\ne0$ and $r'\ne-1$".
   - But $\ell=G^{(4)}_q/D^{(4)}_{q+1}$, $r'$ and $W'$ are defined only when $D^{(4)}_{q+1}\ne0$.
   - Writing $D^{(4)}_{q+1}/D^{(4)}_q=\Delta'/\ell^2$ also needs $G^{(4)}_q\ne0$, equivalently $\Delta'\ne0$.
   - All of these hold in the three cases used: $G^{(4)}_{3u}=\pm G^{(1)}_uD^{(1)}_uD^{(2)}_u$, $G^{(4)}_{3u+1}=\pm D^{(1)}_{u+1}G^{(1)}_uD^{(2)}_u$ and $G^{(4)}_{3u+2}=\pm(D^{(1)}_{u+1})^2G^{(2)}_u$ are nonzero for the $u$ considered, and $\Delta'=1/L_u$, $-1/L'_u$, $(t'-t)/(L'_uL_{u+1})$.
   - *Fix:* list $D^{(4)}_{q+1}G^{(4)}_q\ne0$ among the hypotheses, or note it in each case.
4. **$k=15$ (and, the same way, $k=12$ earlier): $\sigma^{(5)}_p$ is undefined when $D^{(5)}_p=0$.** The formula is written as $(D^{(5)}_p)^2\bigl(h+\frac32\sigma^{(5)}_pT\bigr)$, which involves $\sigma^{(5)}_p$ even when $D^{(5)}_p=0$.
   - The vanishing argument needs the polynomial form $(D^{(5)}_p)^2h+\frac32D^{(5)}_pS^{(5)}_pT$, which is what Lemma tri gives.
   - This is cosmetic. Writing the polynomial form would make "$D^{(5)}_p=S^{(5)}_p=0$, so the determinant vanishes" literally correct.
5. **Small orders.** "The orders with $u\le1$, that is $n\le17$, are checked directly (as are all $n<400$)" is correct. Note that the case $u=1$ (that is, $u=3p+1$ with $p=0$) is formally in the main case "$u\in\cD\cup(\cD-1)$, $u\ge1$". The general bounds do not apply there: my check of the "facts" ($|\hat\Delta|\le\hat r+1$ etc.) fails at $u=1$. So the direct check is genuinely needed and is correctly invoked. Saying "for $u\le1$ the bounds of Proposition q530 are not available" would make this explicit.

## Points checked and found correct (by hand)

- **Block form of $H^{(5)}$:** all nine blocks.
- **Lemma H5(a),(b):** transfer of the hat2 argument, including the exact (signed) relations and the class sizes $n_2$.
- **Lemma H5(c):** zero sets, and positivity: $\theta^{(5)}_{3u},\theta^{(5)}_{3u+2}\ge\hat\theta+\frac12$; q530 for $u=3p,3p+1$ with $p\ge1$; q532 for $u=3p+2$; $\theta^{(5)}_1=3$, $\theta^{(5)}_4=\frac{11}4$.
- **Lemma H5(d):** the row differences (class 2 minus class 1, class 1 minus class 0) give $a\one=cW^{(2)}z_2$ and $a\one=cW^{(1)}z_0$. Then $\lambda''=1+\frac12(\sigma^{(2)}_{n_2}-s')$, $a=1/\theta^{(5)}_N$, and the three last-entry computations.
- **Lemma W5:**
  - decomposition of $N=[\nu_3(i+j+6)]$;
  - Lemma rk1 and pair formulas;
  - bordered determinants (up to item 1);
  - zero sets and their translation to the window $[n-1,n+5]$.
- **Theorem thirteen, reduction:** the $\mathcal G_l$ argument.
- **Reduction formulas:** the digit identities for $k=13,14$ and the substitution into Lemmas red7, red8 and tri.
- **Windows:** $[q-1,q+4]$, $[p-1,p+4]$, $[q,q+5]$, $[q-1,q+5]$, and the containment in $[m-2,m+5]$ for Theorem fivethree.
- **$\lambda\ge\frac12$.**
- **Last entries $\ell$:**
  - $\rho'=0$: kernel vector, $\ell=1/\hat g_u$;
  - $\rho'=1$: $\nu_u/L'_u$;
  - $\rho'=2$: $\nu^{(2)}_u/L_{u+1}$.
- **The listed values for $\rho'=0,1,2$:** $\sigma^{(4)}_q$, $\theta^{(5)}_{q+1}$, $\beta'$, $\Delta'$, $r'$, $W'$. These include $T^{(5)}_{q+1}/T^{(5)}_q=c\hat\delta\hat r/(\hat r+1)$ and $\gamma^{(5)}_q/T^{(5)}_q=\hat\delta(\hat W-\hat\Delta\hat r)/(\hat g_u(\hat r+1))$, which I re-derived from H5(a),(d).
- **Sign and bound arguments:**
  - $u=3p$:
    - the denominator bound $L'-\frac92(L'-\frac37)<0$;
    - $\hat\Delta+L(\hat r+1)<\frac37-\frac{15}7\cdot\frac72$;
    - $4-s-2s^2>0$;
    - $N_1$ tail $\ge-\frac{27/8}{2\cdot 99/49}=-\frac{147}{176}>-1$.
  - $u=3p+1$:
    - $L'(\hat r+1)-\hat\Delta\hat r\ge((2+3\tau')(\hat r+1)-1)/(1+\tau')>0$, using $\tau'\ge2$ if $3\mid p$ and $\hat r+1\ge\frac23$ otherwise;
    - $\hat\Delta+L(\hat r+1)\ge2(\hat r+1)$;
    - $N_2$ tail $=(\hat r+1)(1+t)^2$;
    - $N_1$ tail $\ge-\frac54$.
  - $u=3p+2$: $f_\mu$, the denominators, and the two polynomial inequalities on $[0,3]\times[0,1]$, including $\tau^2(8-3\tau)\ge-9$ for $\tau>\frac83$.
  - Final positivity: $x\ge1$ for $\mu=2$ and $x\ge2$ for $\mu=1$.
- **Degenerate cases (1) and (2):** which quantities vanish; the resulting $P=D^{(4)}_{3u}h^{(5)}_{3u+1}$ and $P=cD^{(4)}_{3u+2}h^{(5)}_{3u+1}$; and the windows for Theorem fivethree and for the $D^{(4)}$ factors. Degenerate case (1) cannot occur at the order $3q+2$ for $k=13$, where the reduction factor $D^{(4)}_{q+1}$ would vanish: that order is not needed. My combinatorial check confirms this.
- **$k=15$ combinatorics:** $\varrho=0,1,2$, the elements $9m+a$ with $a\in\{0,2,6,8\}$, and the windows $[p-1,p+5]$.

## What I computed

The scripts are in `/data/projects/math/sobolewski_ulas/k13b3/review/`. They are independent of the authors' checker; I read the checker only for comparison.

- **`base.py`:** exact integer quantities from the definitions, using flint `fmpz_mat`. $T$ is computed as $\det(X+J)-\det X$, and bordered determinants directly.
- **`thm_check.py` → `thm_check.out`:** Theorem thirteen. For $k=13,14,15$ and $1\le n\le400$, $\det H^{(k)}_n\ne0$ iff $\cD$ meets $[n-2,n+k]$.
  - Determinants are taken modulo $2^{61}-1$, with $10^9+7$ and $998244353$ as fallbacks: an order counts as zero only if all three vanish.
  - **0 mismatches.** The zero sets are e.g. $29..40$ and $83..$ for $k=13$.
- **`h5_check.py` (exact, $0\le u\le21$):** Lemma H5.
  - (a): the three $\pm$ formulas and the three *exact* relations.
  - (b): all $\theta^{(5)}$ formulas wherever $T^{(5)}\ne0$, with $\hat P^1_u$ from its definition.
  - (c): zero sets, and $\theta^{(5)}_n>0$ for all $n\le65$ with $T^{(5)}_n\ne0$.
  - (d): all three $\gamma^{(5)}$ formulas as *exact* equalities.
  - Also $\theta^{(5)}_1=3$ and $\theta^{(5)}_4=\frac{11}4$. **All pass.**
- **`w5_check.py` (exact, $0\le q\le30$, $n\le92$):** Lemma W5.
  - The $D^{(5)}$ formulas, with $D^{(5)}=0$ when a denominator vanishes, and the $G^{(5)}$ formulas, all up to sign.
  - $D^{(5)}_n\ne0$ iff $\cD$ meets $[n-1,n+5]$; $0\le\sigma^{(5)}\le1$; $S^{(5)}=0$ when $D^{(5)}=0$; the $G^{(5)}$ zero sets.
  - The $W^{(4)}$ zero set and $S^{(4)}=0$ when $D^{(4)}=0$. **All pass.**
- **`pphi_check.py`:** reduction formulas and $P/\Phi$ formulas.
  - Reduction formulas, as ratios $\pm2^j$ ($q\le26$, run `pphi_check.py 8`, orders $n\le80$): all reduction formulas for $k=13,14,15$, including the polynomial form for $k=15$. **Pass.**
  - $P^{(5,\mu)}_q/\Phi^{(5)}_q$ for all $u\le26$ with $u\in\cD\cup(\cD-1)\cup(\cD-2)$ (run `pphi_check.py 26 -1`, output `pphi_26.out`). $P$ and $\Phi$ are computed from their definitions. Checks:
    - the general formula from Theorem ten;
    - $\Phi^{(5)}_q=c(\Delta'/\ell^2)D^{(4)}_qT^{(5)}_q(r'+1)$;
    - all listed values for $\rho'=0,1,2$, including $\ell$;
    - the closed formulas for $\rho'=2$ (also at $u=0$ and at $u\in\cD-2$, e.g. $u=4,16$), for $\rho'=1$, and for $\rho'=0$ ($N_1,N_2$);
    - the $f_1,f_2$ formulas for $u=3p+2$, with $\tau_*=\tau'$ or $\tau$, and the two denominator identities;
    - the hat identities $\hat g^2=\hat\delta\hat\Delta$, $\nu\hat\delta=\hat g$;
    - the "facts" for $u=3p$ ($\hat r<-\frac92$, $\hat\beta<0$, $\hat W>0$, $0<\hat\Delta<\frac37$, $s'=1$, $s\in(\frac47,\frac34]$, $\hat\Delta/|\hat r+1|<\frac6{49}$) and for $u=3p+1$, $p\ge1$ ($-1<\hat r<0$, $\hat r+1\ge\frac13$ resp. $\frac23$, $\hat\beta>0$, $\hat W<0$, $s=1$, $|\hat\Delta|\le\hat r+1$).
    - Each formula is tested at $x\in\{1,\frac52,\frac73\}$ and $\mu=1,2$. **All pass.**
- **`sym_check.py` → `sym_check.out` (sympy):**
  - Symbolic re-derivation, from the general formula and the listed values, of the $\rho'=2$ formula and of $r'+1$, of the $\rho'=1$ formula, and of the $\rho'=0$ formulas with $N_2$, $N_1$.
  - Substitution of the q532 values ($\hat r=-(1+\tau)/(1+\tau')$, $\hat\Delta=a/((1+\tau)(1+\tau'))$, $\hat\beta=-\frac a2$, $\hat W=-a/(1+\tau')$, $s'=\tau'/(1+\tau')$, $s=\tau/(1+\tau)$). This gives exactly $f_1,f_2$ over $2(1+\tau_*)(t(1+\tau_*)+3\tau_*+2)$; $a$ cancels. It also gives both denominator identities.
  - Expansion identities for $f_2+2(\cdot)$ and $f_1+4(\cdot)$.
  - Grid minima on $[0,3]\times[0,1]$: 8 and 7 (both positive). $\min_{[0,3]}(\tau^2(8-3\tau)+17\tau+7)=7$. **All OK.**
- **`cases_check.py` → `cases_check.out` (pure combinatorics, $n\le300000$):**
  - For every order with $\cD\cap[n-2,n+k]\ne\emptyset$: the windows for the $D^{(4)}$/$D^{(5)}$ factors and for Theorem fivethree hold.
  - Every $P$-order with $n>17$ falls into one of three classes: $\rho'\in\{0,1\}$ with $u\in\cD\cup(\cD-1)$, $u\ge1$; $\rho'=2$ with $u\in\cD\cup(\cD-1)\cup(\cD-2)$; or degenerate case (1)/(2), at exactly the orders stated.
  - The $k=15$ conditions match the window. **0 exceptions.**

CPU use was kept to a single process.
