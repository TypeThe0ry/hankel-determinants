[RB仙人❤] Current: Shallit Problem 9 / tests complete / the four-generator identity works, the canonical substitution and Gram tests fail, and a seven-bit prime selector survives the extended grid.

The exact wall had **zero integer zeros** for all \(1\le n\le512,\ 0\le k<32768\), covering 16,777,216 determinants. I generated the wall by exact condensation with checked divisions and independently verified selected entries and modular witnesses by Bareiss elimination.

## (a) Four-generator Bezoutian

For the stated split of \(H_{2n}(2k)\), let \(J\) be the down-shift, \(u=e_0\), and \(h(B)=(0,B_{00},B_{10},\ldots,B_{n-2,0})^T\) for a Hankel block \(B\). Put
\[
L=[-OE^{-1}\ \ I],\qquad S=F-OE^{-1}O,\qquad
(g_1,g_2,g_3,g_4)=
\left(
L\binom{h(E)}{h(O)},\
L\binom u0,\
L\binom{h(O)}{h(F)},\
u
\right).
\]
Writing \(v\wedge w=vw^T-wv^T\), applying \(L\) on the left and \(L^T\) on the right to the block displacement gives
\[
JS-SJ^T=g_1\wedge g_2+g_3\wedge g_4.
\]
With \(X=S^{-1}\), let \(P_i(x)=\sum_{j=0}^{n-1}(Xg_i)_j x^j\) and set
\[
(A,B,C,D)=(xP_1,xP_2,xP_3-1,xP_4).
\]
Then
\[
\sum_{i,j=0}^{n-1}X_{ij}x^iy^j
=\frac{A(x)B(y)-B(x)A(y)+C(x)D(y)-D(x)C(y)}{x-y},
\qquad
H_{2n}(2k)=\frac{\det E}{\det X}.
\]
The numerator follows from \(XJ-J^TX=X(JS-SJ^T)X\). The \(-1\) absorbs the first-column boundary term because \(g_4=u\). For a singular pivot, add \(t\) times the reversal matrix to each diagonal block. This preserves the displacement, makes the inverses available over \(\mathbb Q(t)\), and gives the original determinant by evaluating the resulting determinant ratio at \(t=0\) after cancellation.

**Identity verified, canonical substitution dead.** Exact rational tests checked 832 parity splits, of which 816 had an invertible \(E\). A singular-pivot witness is \((n,k)=(3,21)\), where \(H_3(21)=-8\). For the substitution test, I matched the *entire parent Hankel matrix* and \(k\bmod16\). On all four branches, a matched pair had different canonical inverse generators at its children.

| Branch \((b,c)\) | Parent \((n,k)\) pair | Child determinants |
|---|---|---:|
| \((0,0)\) | \((8,17),(8,33)\) | \(3155440,\ 1167689\) |
| \((0,1)\) | \((8,17),(8,33)\) | \(-577186,\ 676795\) |
| \((1,0)\) | \((8,16),(8,32)\) | \(30178609,\ 7261388\) |
| \((1,1)\) | \((8,16),(8,32)\) | \(20135227,\ -1701548\) |

On \((0,0)\), even the **child displacement generators** coincide. Only the bottom-right moment differs, and the shift displacement annihilates that change. The sample contained 3,125 distinct rational displacement coefficients and 10,796 distinct inverse-generator coefficients. These counts bound the size of a literal coefficient alphabet from below. A different encoding with auxiliary state remains open. [Generator log](/data/scratch/s9codex_1206e/shallit9/generators.txt)

## (b) Laurent continued fractions

The normal indices \(H_n(k)\ne0\) are the convergent denominator degrees of the Laurent series over the chosen field. Successive gaps give the partial-quotient degrees. Direct polynomial Euclid agreed with 40 sampled wall columns and independently reproduced the four extended-grid maximum gaps.

| Field | Max degree on requested grid | Max on extended grid | Extended witness \(k;\ \text{degrees}\) |
|---|---:|---:|---|
| \(\mathbb Q\) | 1 | 1 | Every tested index normal |
| \(\mathbb F_2\) | 27 | 41 | \(3838;\ 237\to278\) |
| \(\mathbb F_3\) | 12 | 13 | \(11996;\ 495\to508\) |
| \(\mathbb F_5\) | 9 | 9 | \(16;\ 12\to21\) |
| \(\mathbb F_7\) | 7 | 8 | \(920;\ 334\to342\) |

**Degree-one over \(\mathbb Q\) survives on the tested grid.** For each modular normality mask, the two-dimensional \(2\)-kernel had **5,461 distinguishable elements** through depth six. I compared every low-bit residue map on the same \(8\times64\) rectangle, including across depths. This rules out smaller \(2\)-kernels and leaves finiteness unresolved. [Euclid log](/data/scratch/s9codex_1206e/shallit9/continued_fractions.txt) · [Extended wall log](/data/scratch/s9codex_1206e/shallit9/wall_stream.txt)

## (c) Nonvanishing tests

**Gram determinant dead.** For the four-column displacement matrix \(G\), \(\det(G^TG)=0\) at \((8,8)\) despite \(H_8(8)=288\). On the doubling branch \((8,0)\mapsto(16,0)\), the Gram determinant changes from \(900\) to \(4934884/8303\).

**All 24 fixed prime powers dead.** The counts below are the numbers of zeros modulo \(p^e\) on the requested grid. The \(e=6\) witness for each prime also kills all five smaller exponents.

| \(p\) | \(e=1\) | \(e=2\) | \(e=3\) | \(e=4\) | \(e=5\) | \(e=6\) | First \(p^6\) witness \((n,k)\) |
|---|---:|---:|---:|---:|---:|---:|---|
| 2 | 259466 | 172601 | 110011 | 69705 | 42520 | 26481 | \((5,6)\) |
| 3 | 172367 | 69766 | 24421 | 8413 | 2758 | 921 | \((17,51)\) |
| 5 | 105085 | 23896 | 5116 | 1060 | 209 | 45 | \((37,64)\) |
| 7 | 74188 | 11677 | 1681 | 253 | 31 | 6 | \((56,110)\) |

**The residue selector survives at \(m=7,e=6\) on the extended grid.** The requested grid needed only \(m=4\). On the extended grid, \(m=4,5,6\) left 9, 3, and 1 classes uncovered. The last obstruction, at \(m=6\), is residue \((2,7)\bmod64\). Within that class the witnesses for \(2^6,3^6,5^6,7^6\) are respectively \((130,839),(450,7),(130,583),(386,647)\), all independently checked. At \(m=7\), all 16,384 classes admit a prime. The exported table selects the smallest surviving prime in each class. No tested determinant vanished modulo all four sixth powers at once. The table was fitted and checked on the same finite grid. [Requested-grid log](/data/scratch/s9codex_1206e/shallit9/wall.txt) · [Selector table](/data/scratch/s9codex_1206e/shallit9/selector_m7.txt)

The tests ran sequentially in the scratch workspace and took about **54 seconds of recorded test time**, excluding compilation. [Reproduce with run.sh](/data/scratch/s9codex_1206e/shallit9/run.sh)
