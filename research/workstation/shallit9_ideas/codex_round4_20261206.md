[RB仙人❤] Current: Shallit Problem 9 / both rational Schur formulas verified / the order-64 wall has exact minimal dyadic rank **242** with zero padding.

### Exact rational recursion

Write \(M_n(b;k)=(b_{k+i+j})_{0\le i,j<n}\). The substitution has first-letter map \(e=(1,2,1,3)\) and second-letter map \(o=(2,3,4,2)\), so \(a_{2t}=e(a_t)\) and \(a_{2t+1}=o(a_t)\). Set
\[
E=M_n(e\circ a;k),\quad O=M_n(o\circ a;k),\quad
F=M_n(e\circ a;k+1),\quad G=M_n(o\circ a;k+1).
\]
Putting the even indices first in both rows and columns gives
\[
H_{2n}(2k)=\det\begin{pmatrix}E&O\\O&F\end{pmatrix},
\qquad
H_{2n}(2k+1)=\det\begin{pmatrix}O&F\\F&G\end{pmatrix}.
\]
For the odd case, swap the two column blocks to pivot on \(F\).

With \(d_E=\det E\) and \(d_F=\det F\), the resulting size-\(n\) formulas are
\[
\boxed{H_{2n}(2k)=
 \frac{\det\!\left(d_EF-O\,\operatorname{adj}(E)O\right)}{d_E^{\,n-1}}},
\qquad
\boxed{H_{2n}(2k+1)=(-1)^n
 \frac{\det\!\left(d_FF-G\,\operatorname{adj}(F)O\right)}{d_F^{\,n-1}}}.
\]
These are identities over \(\mathbb Q\) with exact integer quotients. If the displayed pivot is singular, choose \(n\) independent columns from the top \(n\) rows and move them to the front. Apply the same formula with the new blocks and include the column-permutation sign. If those rows have rank below \(n\), the child determinant is zero.

To expose the parent determinants and cofactors, let \(A_r=M_n(a;k+r)\), \(h_r=H_n(k+r)\), and, when \(h_r\ne0\), define
\[
L_r(X)=I+\frac{\operatorname{adj}(A_r)}{h_r}(X-A_r).
\]
Then \(X=A_rL_r(X)\). For the even lane take \((U,V,W,T)=(E,O,O,F)\), and for the odd lane take \((F,O,G,F)\). With \(\ell=0,1\) for the two lanes and \(S=T-WU^{-1}V\), the parent-relative form is
\[
\boxed{H_{2n}(2k+\ell)=(-1)^{n\ell}h_\ell h_{\ell+1}
       \det L_\ell(U)\det L_{\ell+1}(S)}.
\]
Here \(U^{-1}=L_\ell(U)^{-1}\operatorname{adj}(A_\ell)/h_\ell\). The even lane uses \(h_0,h_1\), and the odd lane uses \(h_1,h_2\). All entries of \(E,O,F,G\) come from the windows of \(A_0,A_1\). The exact Schur tests passed **467 cases**, including **64** independent direct Bareiss comparisons. The parent-cofactor form passed **185** additional checks.

### Smallest closed family found

I used two-coordinate \(\mathbb Z\)-linear closure under all four maps \(f(n,k)\mapsto f(2n+b,2k+c)\), with \(H_0(k)=1\) and the wall set to zero above order \(N\).

| Order cutoff \(N\) | Exact minimal rank |
|---:|---:|
| 8 | 43 |
| 16 | 72 |
| 32 | 144 |
| 64 | **242** |

The rank calculation covers every \(k\ge0\) and every dyadic depth. At base order \(m\), each dyadic descendant depends on at most \(2m+3\) consecutive letters starting at the base shift. All such factors can be enumerated from substitution images of the nine legal adjacent pairs. At scale \(128\) and deeper, the order-64 wall is supported at base order zero, and the descendants depend only on those nine pairs. Closing that tail under the two shift decimations and eliminating over the integers gives rank 242. Evaluation on the finite factor representatives embeds the generated module in a finite-rank free abelian group, so its rank is the minimum number of integer-linear states.

For the **unpadded** wall, a separate dyadic-kernel minor gives a lower bound of **135 states** using only orders through 63. The full-wall rank remains open. At the matrix-entry level, the four letter-indicator channels close exactly over \(\mathbb Z\).

### Alive and dead

| Candidate | Result |
|---|---|
| Natural pivots always invertible | **Dead.** \(E\) is singular at \((n,k)=(3,20)\) although \(H_6(40)=-640\). The odd pivot \(F\) is singular at \((3,19)\) although \(H_6(39)=-132\). |
| Small-rank Schur correction \(WU^{-1}V\) | **Dead for any rank bound below 32.** Both lanes have correction rank 32 at \((32,0)\). |
| Low displacement rank of the Schur complement | **Alive, proved.** For the down-shift \(J\), \(\operatorname{rank}(JS-SJ^\top)\le4\), and the interior submatrix has rank at most 2. The block Hankel displacement is supported on the first row and column of each channel. Schur elimination preserves the rank bound. |
| Even-child sign \((-1)^n\operatorname{sgn}(h_0h_1)\) | **Dead.** At \((1,7)\), \(h_0h_1=8\) and \(H_2(14)=2\). |
| Either sign makes the even correction smaller than \(\lvert h_0h_1\rvert\) | **Dead.** At \((1,3)\), the product is \(6\) and the child is \(-14\). The smaller correction has magnitude \(8\). The largest tested child-to-product magnitude ratio was about \(8.09\times10^{11}\). |
| Parent gcd divides the child | **Dead.** At \((4,29)\), the parents are \((-3,12,-30)\), with gcd \(3\), and the even child is \(743\). |

The exhaustive factor check found **zero vanishing determinants across 28,229 distinct windows** for \(1\le n\le64\), covering all shifts. The tests took about **103 seconds** total, with one thread per run.

- [Schur, cofactor, and counterexample tests](/data/scratch/s9codex_1206d/shallit9_test.py) · [results](/data/scratch/s9codex_1206d/shallit9_results.txt)
- [Exact closure and exhaustive window tests](/data/scratch/s9codex_1206d/shallit9_closure.py) · [closure results](/data/scratch/s9codex_1206d/shallit9_closure_results.txt) · [window results](/data/scratch/s9codex_1206d/shallit9_windows_results.txt)
