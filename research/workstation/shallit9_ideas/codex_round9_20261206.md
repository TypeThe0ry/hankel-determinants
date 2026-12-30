[RB仙人❤] Current: Shallit Problem 9 / exact Mahler system and convergent-prefix substitution derived / denominator tests complete

**Alive:** the \(4\times4\) Mahler system gives an exact two-tail substitution and a rule for reconstructing child convergents from parent convergent prefixes. **Dead:** a bounded-degree correction for both branches, or a finite set of correction polynomials up to units. The odd branch has a dyadic family with reduced correction degree exactly \(2j\). The even branch reaches the same degree throughout the tested range. Its unboundedness remains unproved here.

## Mahler system and convergent substitution

Let \(F_r(z)=\sum_{n\ge0}[a_n=r]z^n\) and \(F=(F_1,F_2,F_3,F_4)^\mathsf T\). Each column encodes the two letters in one substitution image, so
\[
F(z)=M(z)F(z^2),\qquad
M(z)=
\begin{pmatrix}
1&0&1&0\\
z&1&0&z\\
0&z&0&1\\
0&0&z&0
\end{pmatrix},
\qquad A(z)=(1,2,3,4)F(z).
\]
Write \(M(z)=L+zR\), with \(Le_c=e_{\ell(c)}\) and \(Re_c=e_{r(c)}\) for the first and second letters of the image of \(c\). For the indicator tails \(G_k(x)=\sum_{s\ge0}e_{a_{k+s}}x^{-s-1}\), the exact forward map is
\[
\begin{aligned}
G_{2k}(x)&=(xL+R)G_k(x^2),\\
G_{2k+1}(x)&=xR\,G_k(x^2)+L\,G_{k+1}(x^2).
\end{aligned}
\]
Applying the row \((1,2,3,4)\) gives the scalar tails. In reverse, the coefficients of \(x^{-2s-1}\) in \((T_{2k},T_{2k+1})\) are the pair \((\ell(a_{k+s}),r(a_{k+s}))\). Decode it by \(12\mapsto1,\ 23\mapsto2,\ 14\mapsto3,\ 32\mapsto4\) to recover \(T_k\), then use \(T_{k+1}=xT_k-a_k\).

For **pure squaring**, the polynomial part commutes with \(x\mapsto x^2\), as do subtraction and reciprocation. If \(T_k=[0;b_1,b_2,\ldots]\), then \(T_k(x^2)=[0;b_1(x^2),b_2(x^2),\ldots]\). Its \(i\)-th convergent is \(p_i^{(k)}(x^2)/q_i^{(k)}(x^2)\), in lowest terms by the substituted Bézout identity.

For the **actual child tails**, there is an exact rule on the convergents in the normal range. Expand the degree-\(j\) convergents of \(T_k,T_{k+1}\) through \(x^{-2j}\), giving letters \(u_s,v_s\) for \(0\le s<2j\). Interleave \(\ell(u_s),r(u_s)\) for the even child and \(r(u_s),\ell(v_s)\) for the odd child. These are their first \(4j\) moments. Taking the degree-\(2j\) Padé approximant of each prefix gives the corresponding child convergent whenever \(H_{2j}\) is nonsingular. This is a coefficient substitution followed by Padé reconstruction. Pure squaring alone doubles every partial-quotient degree and skips the odd denominator degrees.

## Exact denominator tests

For each \((j,k,\epsilon)\), I reduced
\[
\frac{q^{(2k+\epsilon)}_{2j}(x)}{q^{(k)}_j(x^2)}=\frac{U}{V}
\quad\text{over }\mathbb Q[x].
\]
The **correction degree** is \(\deg U=\deg V=2j-\deg\gcd\). Counts identify polynomials up to nonzero rational multiples and count ratios as pairs of such polynomial types.

For \(j\le7\), the table is **exhaustive over all shifts**. A comparison depends on at most \(2j+1\) consecutive parent letters. Every such factor lies in two adjacent substitution blocks of length \(2^{\lceil\log_2(2j+1)\rceil}\). The adjacent pairs are exactly \(12,14,21,22,23,31,32,41,42\), obtained by closing the four internal pairs under the boundary map \((a,b)\mapsto(r(a),\ell(b))\). I enumerated all distinct factors from those blocks and used one representative shift per factor. In the gcd columns, exponents denote multiplicity.

| \(j\) | Parent factors | Even gcd degrees | Odd gcd degrees | Max correction degree | Distinct \(U\) | Distinct \(V\) | Distinct ratios |
|---:|---:|:---|:---|---:|---:|---:|---:|
| 1 | 15 | \(0^{14},2^1\) | \(0^{15}\) | 2 | 22 | 9 | 23 |
| 2 | 28 | \(0^{27},4^1\) | \(0^{28}\) | 4 | 49 | 23 | 50 |
| 3 | 42 | \(0^{42}\) | \(0^{42}\) | 6 | 77 | 35 | 77 |
| 4 | 56 | \(0^{55},8^1\) | \(0^{56}\) | 8 | 105 | 50 | 105 |
| 5 | 70 | \(0^{70}\) | \(0^{70}\) | 10 | 133 | 63 | 133 |
| 6 | 84 | \(0^{84}\) | \(0^{84}\) | 12 | 161 | 77 | 161 |
| 7 | 98 | \(0^{98}\) | \(0^{98}\) | 14 | 189 | 91 | 189 |

At \(k=0,j=1\), the monic polynomials are
\[
q^{(0)}_1(x^2)=x^2-2,\qquad
q^{(0)}_2(x)=x^2-\tfrac12x-1,\qquad
q^{(1)}_2(x)=x^2+x-\tfrac52.
\]
Both gcds are \(1\), so even the degree-2 example requires a rational correction with a nonconstant denominator. At \(k=j=1\), the even comparison instead cancels completely, with both monic denominators \(x^2-1\).

The larger **sample** tested \(k=0,\ldots,127\) and \(j=1,\ldots,64\) in both branches. At \(k=0\) both gcds were \(1\) at every \(j\), giving the full degree \(2j\) in each branch. Across all 16,384 comparisons there were 26 nontrivial gcds. Each was an even-branch full cancellation with monic gcd \(x^{2j}-1\). At \(j=8,16,17,32,64\), the sample had respectively \(179,255,256,256,256\) distinct ratios, with maxima \(16,32,34,64,128\). Through \(j=64\) it had 14,987 distinct numerator types, 7,467 denominator types and 14,989 ratio types.

## Proof of unbounded odd-branch correction

Let \(j=2^m\), \(k=j\) and \(N=2j\). Since \(a_1=a_2=2\), the parent tail starts with two copies of \(\sigma^m(2)\), and the even child with two copies of \(\sigma^{m+1}(2)\). The corresponding monic Padé denominators are \(x^j-1\) and \(x^N-1\). To see uniqueness, the periodic block polynomial is coprime to its period polynomial, as follows.

Put \(C=L+R\), \(D=L-R\). Let \(W_r\) have columns given by the numeric words \(\sigma^r(c)\). For the block \(\sigma^h(2)\), reducing its ordinary coefficient polynomial modulo \(x^{2^r}+1\), \(0\le r<h\), gives the coefficient vector \(W_rDC^{h-r-1}e_2\). Indeed, each \(\sigma^{r+1}(c)\) contributes the difference of its two halves. These vectors are nonzero:

- For \(r\ge2\), \(W_2\) has determinant \(10\), and the recursion \(W_{r+1}=\binom{W_rL}{W_rR}\) preserves column rank four since \(\binom LR\) has rank four.
- For \(t=0,1,2,3\), the vectors \(DC^te_2\) are \((0,1,-1,0)\), \((1,1,-1,-1)\), \((2,-1,0,-1)\), and \((4,0,-2,-2)\). Their images under each of \(W_0,W_1\) are also nonzero. For \(t\ge3\) the vectors double at each step, since \(C^4e_2=2C^3e_2\).

The block polynomial is positive at \(1\). Together these checks exclude every cyclotomic factor of \(x^{2^h}-1\). Rotation or reversal of the block preserves coprimality. A periodic length-\(d\) sequence with this property has an invertible \(d\times d\) Hankel matrix: its Fourier coefficients at the \(d\)-th roots of unity are all nonzero, so the Hankel matrix factors as a Vandermonde matrix, a nonsingular diagonal matrix, and the transposed Vandermonde matrix.

Now let \(P/(x^N-1)\) be the periodic tail formed by rotating \(\sigma^{m+1}(2)\) one place to the left. The actual odd tail \(T_{N+1}\) agrees with it through moment \(2N-2\). At moment \(2N-1\) the coefficient changes from \(2\) to \(1\), because the next block is \(\sigma^{m+1}(3)\). Thus the odd tail has the same invertible \(H_N\). For its monic degree-\(N\) Padé denominator \(q\), the first \(N\) negative-power coefficients of \(qT_{N+1}\) vanish. The changed moment contributes \(-x^{-N}\) to that product at these orders, so
\[
Pq\equiv 1\pmod{x^N-1}.
\]
Hence \(\gcd(q,x^N-1)=1\). The odd correction has degree \(N=2j\) for every dyadic \(j\), while the even correction for the same \((j,k)\) is \(1\) up to a unit. This proof uses denominators indexed by **degree** and is independent of normality at smaller degrees. In the normal range those are exactly the convergent indices in the question.

The finite-polynomial correction induction therefore fails. The indicator-tail substitution and the normality question beyond the tested range remain open as a route and a proof obligation, respectively.

[Exact test program](/data/scratch/s9codex_1206i/shallit_cf.py) · [Full run summary](/data/scratch/s9codex_1206i/shallit_cf_summary.txt) · [Exhaustive \(j\le7\) gcds and corrections](/data/scratch/s9codex_1206i/shallit_cf_exhaustive_j1-7.csv) · [Per-shift \(j\le7\) records](/data/scratch/s9codex_1206i/shallit_cf_j1-7.csv)
