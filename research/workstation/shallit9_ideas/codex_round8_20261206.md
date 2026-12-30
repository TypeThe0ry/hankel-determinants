[RB仙人❤] Current: Shallit Problem 9 / the exact cyclotomic formula is verified on every offset through \(j=7\) for powers of two / the all-scale nonvanishing question remains open.

The new mechanism is a **principal subresultant of the Hankel window itself**. It gives an exact nonvanishing test: the polynomial Euclidean algorithm must visit degree \(n\). The test uses neither an inverse of the auxiliary certificate matrix nor a Jacobi complement. It certified **68,895 factor-offset cases**, including every offset through \(n=512\) for powers of two and through \(j=7\) for each of \(3\cdot2^j,5\cdot2^j,7\cdot2^j\).

## 1. Block and cyclotomic formulas

Use zero-based indexing. Write \(N=2^j\), \(n=mN\), \(L=2n\), and \(k=qN+r\), with \(0\le r<N\). Put \(s_h=a_{q+h}\), \(w_s=\phi^j(s)\), and let \(W_s(X)\) be the coefficient polynomial of \(w_s\), in reading order.

Take \(b_0,\ldots,b_{L-1}\) to be the length-\(L\) window at \(k\), and set \(B(X)=\sum_{t=0}^{L-1}b_tX^t\). The determinant uses only \(b_0,\ldots,b_{L-2}\), so \(b_{L-1}\) is a free completion. For \(m=1\), the window is cut from \(w_xw_yw_z\). Its first \(2N-1\) entries need only two blocks when \(r\le1\), and need the third when \(r\ge2\). The four images share a substitution rule, but a single position-independent letter relabeling does not generate them from one image: \(\phi^2(1)=1223\) has a repeated letter and \(\phi^2(2)=2314\) has four distinct letters.

Let \(P_r\) retain coefficients of degrees \(0,\ldots,r-1\). In \(\mathbb Z[X]/(X^L-1)\), the natural completion is

\[
B(X)=X^{-r}\left(
\sum_{h=0}^{2m-1}X^{hN}W_{s_h}(X)
+P_r(W_{s_{2m}}-W_{s_0})(X)
\right).
\]

The shift wraps the first \(r\) letters of \(w_{s_0}\) to the end. The prefix term replaces those letters by the first \(r\) letters of \(w_{s_{2m}}\). For \(m=1\), the bracket is \(W_x+X^NW_y+P_r(W_z-W_x)\).

Reversing the Hankel columns gives the sum of an upper and a strictly lower triangular Toeplitz matrix:

\[
(HJ)_{i,h}=b_{n-1+i-h}
=\begin{cases}
b_{n-1+i-h},&i\le h,\quad b_{n-1+i-h}\in(b_0,\ldots,b_{n-1}),\\
b_{n+(i-h-1)},&i>h,\quad b_{n+(i-h-1)}\in(b_n,\ldots,b_{2n-2}).
\end{cases}
\]

Here \(H\) is the Hankel matrix and \(J\) is column reversal. Both coefficient lists come from the block splice above. They share the cyclic diagonal values exactly when \(b_{n+t}=b_t\) for \(0\le t<n-1\).

For each \(\zeta^L=1\), the prefix term is itself a linear expression in the cyclotomic evaluations:

\[
P_r(W_{s_{2m}}-W_{s_0})(\zeta)
=\frac1L\sum_{\eta^L=1}
  \bigl(W_{s_{2m}}(\eta)-W_{s_0}(\eta)\bigr)
  \sum_{t=0}^{r-1}(\zeta/\eta)^t .
\]

Fourier inversion writes \(b_{i+h}=L^{-1}\sum_{\zeta^L=1}B(\zeta)\zeta^{-(i+h)}\). Applying Cauchy–Binet to this factorization gives the requested polynomial:

\[
\boxed{\displaystyle
H_n(k)=L^{-n}
  \sum_{\substack{S\subseteq\mu_L\\|S|=n}}
    \left(\prod_{\zeta\in S}B(\zeta)\right)
    \prod_{u<v}(\zeta_v^{-1}-\zeta_u^{-1})^2 .
}
\]

When the completion is \(ww\), the weights vanish on \(\zeta^n=-1\), leaving at most one summand. This recovers the round-7 product. For general windows, several terms can contribute and cancel.

## 2. A resultant coefficient that tests \(H_n(k)\) directly

Set \(F=X^{2n}-1\) and \(G=XB\bmod F\). Since \(b_{2n-2}>0\), \(\deg G=2n-1\) for any completion. Consider the coefficient map on \(\deg U<n-1\), \(\deg V<n\) that takes \(UF+VG\) to its coefficients in degrees \(n,\ldots,3n-2\). Its determinant is the principal subresultant coefficient of index \(n\), up to the Sylvester ordering convention.

In ascending coefficient order with the \(U\)-columns first, the first \(n\) rows have zero in those columns. The remaining \(n-1\) rows have an identity in the \(U\)-columns. The first \(n\) rows of the \(V\)-columns are \((b_{n-1+i-h})_{i,h}\), namely \(HJ\). Thus the determinant of this map is exactly \((-1)^{n(n-1)/2}H_n(k)\).

This gives an equivalent Euclidean test over any field where \(G\) has degree \(2n-1\):

\[
\boxed{\displaystyle
H_n(k)\ne0
\quad\Longleftrightarrow\quad
\text{the first Euclidean remainder of degree at most \(n\) has degree \(n\)}.
}
\]

To see the equivalence, the coefficient map has a kernel exactly when there is a nonzero \(V\) of degree below \(n\) with \(\deg(VG\bmod F)<n\). Write the successive remainders as \(R_i\equiv V_iG\pmod F\), starting with \(R_0=F,\ R_1=G\). The Euclidean recurrences give \(\deg V_i=2n-\deg R_{i-1}\) for \(i\ge1\). At the first \(R_i\) of degree at most \(n\), this gives \(\deg V_i<n\). If \(\deg R_i<n\), \(V_i\) supplies a kernel witness. If \(\deg R_i=n\), the two consecutive pairs \((R_{i-1},V_{i-1})\), \((R_i,V_i)\) form a polynomial basis of the congruence module \(R\equiv VG\pmod F\). Canceling their leading terms to get \(\deg R<n\) forces \(\deg V\ge n\): in a combination \(A R_{i-1}+D R_i\), cancellation requires \(\deg D=\deg A+\deg R_{i-1}-n\), and the resulting \(V\) has degree \(\deg A+n\).

The ordinary resultant already fails as a nonvanishing test on occurring windows:

| \(n,k\) | Natural completion | Vanishing factor of \(B\) | \(H_n(k)\) |
|---|---|---|---:|
| \(2,12\) | `1232` | \(X+1\) | \(-1\) |
| \(3,10\) | `141232` | \(X^2-X+1\) | \(-34\) |

Conversely, invertible ambient multiplication alone gives no general implication for the minor. For the synthetic window `111121`, \(\operatorname{Res}(X^6-1,B)=7\) and the order-3 Hankel determinant is zero. Its Euclidean degrees jump from \(4\) to \(1\), skipping \(3\).

I took the earlier `314` and `321` auxiliary-certificate zeros as given. The new test acts on actual Hankel windows. At the first occurrences of those literal triples, \(H_3(5)=-27\) and \(H_3(22)=-7\). The finite triple list reduces the input alphabet, while an all-scale proof still has to control the central Euclidean degree for growing \(j\) and all \(0\le r<2^j\).

## 3. All offsets and the odd-multiplier families

The exact factor generator closes the pair `12` under all length-2 factors of the images of admitted pairs. For length \(\ell\ge3\), it takes both alignments in the images of the length-\(\lfloor(\ell+2)/2\rfloor\) factors. Every generated factor occurs, and every occurrence has one of those two alignments. This gives **9 pairs and 15 triples**, so I used the enumerated sets in place of \(p(\ell)=7\ell-7\) at these short lengths.

```text
pairs:   12 14 21 22 23 31 32 41 42
triples: 122 123 141 142 212 223 231 232 312 314 321 322 323 412 423
```

For general \(m\), the same recursion gives \(42,70,98\) contexts of length \(2m+1\) for \(m=3,5,7\), respectively. Sweeping each context and every offset covers all \(k\).

**The period-\(n\) product mechanism fails at every scale for \(m=5,7\), and for \(m=3\) once \(j\ge1\).** A periodic Hankel window of length \(4q-1\) and period \(2q\) compares two equal strings of length \(2q-1\). The comparisons include \(q-1\) complete aligned substitution blocks, at either starting parity. The four two-letter images are distinct, so decoding the complete blocks gives a parent window of length \(2q-1\) and period \(q\). The exact factor enumeration gives no periodic Hankel window at periods \(5,6,7\). Descent rules out every higher scale in those three branches. At period \(3\) the sole periodic length-5 factor is `23223`. Thus the strong-repetition lengths in the premise do not supply the near-square needed by the circulant determinant here. Concrete failures of the repetition condition at \(k=0\) include `1223231`’s length-5 prefix `12232`, the length-9 window `122323142`, and the length-13 window `1223231423141` for \(n=3,5,7\), respectively.

| \(m\) | Exact integer determinant cross-check | Euclidean nonvanishing certificate | Observed Hankel zeros |
|---:|---|---|---:|
| 1 | \(j=0\ldots7\), 3,825 cases | \(j=0\ldots9\), 15,345 cases | 0 |
| 3 | \(j=0\ldots4\), 1,302 cases | \(j=0\ldots7\), 10,710 cases | 0 |
| 5 | \(j=0\ldots4\), 2,170 cases | \(j=0\ldots7\), 17,850 cases | 0 |
| 7 | \(j=0\ldots4\), 3,038 cases | \(j=0\ldots7\), 24,990 cases | 0 |

The first run evaluated the Fourier factorization in a finite field containing the required roots, checked the reconstructed entries and their exact integer determinants against the direct windows, and explicitly expanded the subset sum for \(n\le7\). The second run used the free completion \(b_{2n-1}=0\). Every case passed with the first prime, \(10^9+7\), with zero fallbacks and zero unresolved cases. A nonzero modular result certifies the corresponding integer determinant, so these are finite-range proofs. Extending the degree criterion uniformly in \(j\) is the remaining step.

Both runs exited successfully using one thread each. The recorded case times total about **90 s** and **208 s**.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -B shallit9_test.py
python -B shallit9_subresultant.py
```

- [Fourier and exact determinant test](/data/scratch/s9codex_1206h/shallit9_test.py) · [run log](/data/scratch/s9codex_1206h/shallit9_test.log)
- [Subresultant and repetition test](/data/scratch/s9codex_1206h/shallit9_subresultant.py) · [run log](/data/scratch/s9codex_1206h/shallit9_subresultant.log)
