[RB仙人❤] Current: Shallit Problem 9 / ten falsification tests completed / five strategies survived and five failed.

The growing-prime pair-collision bound certified \(H_n(k)\ne0\) for **every offset \(k\)** through order \(48\). The \(2\)-adic Schur formula held in all **10,752 modular checks**, including cases where the leading block was singular mod \(2\). The tests used exact integer, rational, or finite-field arithmetic. Each group ran in under 42 seconds, and peak concurrency was two single-threaded test processes.

### Growing primes

For tests 1–3, let \(P(n)\) be the larger of \(4n+5\) and the sixth prime greater than \(2n+1\). Use the band \(\mathcal B_n=\{p:2n+1<p\le P(n)\}\).

1. **ALIVE — Bound pairwise collisions within each dyadic block class.** Take the least power of two \(L\ge 2n-1\). Each window is determined by \(r=k\bmod L\) and one of nine legal adjacent parent pairs. For a fixed pair, let \(Z_p\) be the residues \(r\) that give a zero mod \(p\). Prove
   \[
   \sum_{p<q,\ p,q\in\mathcal B_n}|Z_p\cap Z_q|
   < \binom{|\mathcal B_n|}{2}.
   \]
   An all-bad residue would contribute the entire right-hand side on its own. The proof target is a bound on the aggregate intersections by splitting residues at successive binary scales. **Test (41.3 s):** all 30,717 classes of pair and residue through \(n=48\). The largest fraction of the collision budget used was \(2/15\). Pairwise disjointness itself fails at \((n,k)=(7,87)\), where \(H_7(87)=-391=-17\cdot23\).

2. **ALIVE — Budget prime losses across the dyadic ancestry.** From \((n,k)\), halve the order by flooring and expand each offset \(t\) to \(\lfloor t/2\rfloor,\lfloor t/2\rfloor+1\). At each level, count a prime once if it fails at any node. A total strictly below \(|\mathcal B_n|\) leaves one prime that works throughout the ancestry, including at the target. This gives an induction target in which the same prime is available for every lower-order pivot. **Test (3.47 s):** \(1\le n\le40,\ 0\le k<160\). The budget never ran out, and at least three primes survived each ancestry. An arbitrary witness does fail to propagate: \(11\nmid H_4(9)=-70\), while \(H_2(5)=11\).

3. **DEAD — Model a \(p\)-shift as a rank-two change.** A bounded-rank change under \(k\mapsto k+p\) would let a periodic model transfer modular information between windows using only a small correction. **Test (0.05 s):** 5,664 comparisons over \(2\le n\le24,\ 0\le k<32,\ p\in\mathcal B_n\). At \((n,k,p)=(3,3,11)\), the windows `32314` and `32231` give a rank-three difference mod \(11\). At \((24,0,53)\) the difference has full rank \(24\).

### Exact arithmetic mod \(2^j\)

4. **ALIVE — Eliminate the odd-pivot part of the leading block.** Write \(A_n(k)=(a_{k+i+j})\). Let \(E,O\) be the entrywise first- and second-child maps applied to \(A_n(k)\), let \(F\) be the first-child map applied to \(A_n(k+1)\), and set \(G=\mathbf1_{A_n(k)\ne1}\). The even–odd permutation gives blocks \(\left(\begin{smallmatrix}E&O\\O&F\end{smallmatrix}\right)\). Adding the top block row to the bottom and the left block column to the right gives
   \[
   M=\begin{pmatrix}E&C\\C&D\end{pmatrix},\qquad
   C=3J+2G,\qquad D=F-E+6J+4G,
   \]
   with \(J\) the all-ones matrix. Over \(\mathbb Z/2^j\), choose a maximal nonsingular mod-\(2\) minor \(U\) of \(E\). Move it to the leading corner by row and column permutations of combined sign \(\epsilon\), writing the other blocks as \(V,W,T\). Then the exact formula is
   \[
   H_{2n}(2k)\equiv
   \epsilon\det(U)\det(T-WU^{-1}V)\pmod{2^j}.
   \]
   If \(E\) is invertible mod \(2\), this is \(\det(E)\det(D-CE^{-1}C)\). The formula uses the two coarse Hankel **matrices** through their entrywise child maps. **Test (6.11 s shared with 5):** \(1\le n\le16,\ 0\le k<96,\ j\in\{1,2,3,4,6,8,12\}\). All 10,752 residues matched exact determinants. In 698 of the 1,536 cells, \(E\) was singular mod \(2\).

5. **DEAD — Bound the valuation by the parity corank plus one.** After eliminating all odd pivots, let \(r\) be the mod-\(2\) corank and \(S\) the remaining \(r\times r\) even block. Factoring \(2\) from each row gives \(v_2(H)=r+v_2(\det(S/2))\). The proposed shortcut was \(v_2(H)\le r+1\). **Test:** the same 1,536 cells. At \((n_{\rm actual},k_{\rm actual})=(4,4)\), \(H=80\), \(r=1\), and \(v_2(H)=4\). At \((32,32)\), \(r=3\) and \(v_2(H)=19\). A fixed extra bit of precision is insufficient.

### Generating functions and Padé over \(\mathbb Z[[x]]\)

For \(F_k(x)=\sum_{i\ge0}a_{k+i}x^i\), the order-\(n\) Padé kernel consists of \(Q\) with \(\deg Q<n\) whose coefficients in \(QF_k\) vanish in degrees \(n-1,\ldots,2n-2\). Its matrix is the Hankel matrix with columns reversed. The following three tests took **4.16 seconds combined**.

6. **ALIVE — Reduce a block crossing to a corner correction of a periodic Padé system.** At a seam between two length-\(L\) substituted blocks, periodically repeat the block supplying more of the \(2n-1\) moments. Its series has denominator \(1-x^L\). The \(q\) moments on the shorter side change only a \(q\times q\) corner \(I\times I\) of the Hankel matrix. For an invertible periodic base \(M_0\), the remaining proof obligation is nonsingularity of
   \[
   I_q+(M_0^{-1})_{I,I}\Delta_{I,I},
   \]
   where \(\Delta\) is the actual-minus-periodic correction. **Test:** all 4,158 seam-crossing classes for \(2\le n\le22\) had invertible periodic bases. The determinant reduction matched exact arithmetic in 288 selected cases. The correction reached \(q=21\), so controlling its determinant for long seams is the main obstacle.

7. **DEAD — Preserve inertia along the periodic-to-full Padé pencil.** For the two block polynomials \(U,V\), split the exact local rational series using
   \[
   \frac{2(U+x^LV)}{1-x^{2L}}
   =\frac{U+V}{1-x^L}+\frac{U-V}{1+x^L}.
   \]
   Let \(S,T\) be the corresponding local Hankel matrices. The proposal was to certify \(S+T\) by proving \(S+tT\) stays nonsingular for \(0\le t\le1\) when \(S\) is invertible. **Test:** among 6,516 window classes, \((n,k)=(2,13)\) gave \(\det(S+tT)=14-32t-2t^2\), which changes sign from \(14\) to \(-20\). The exact coefficient split still holds.

8. **ALIVE — Use any invertible block in the parity-split Padé equations.** Split both the equations and the unknowns into even and odd indices. In Hankel order the three possible coarse pivots are \(E,F,O\). A single invertible \(E\) or \(F\) gives a usual Schur reduction. If \(O\) is invertible, swapping the two block columns gives a Schur reduction with \(O\) as the pivot. The proof target is to induct on the reduced Padé system while allowing the pivot to vary. **Test:** all 1,638 even-order, even-offset window classes through order \(22\) had at least one invertible pivot over \(\mathbb Q\). The stronger rule requiring either both diagonal pivots or the off-diagonal pivot fails at \((10,188)\), where \((\det E,\det F,\det O)=(0,4,0)\) but \(H_{10}(188)=208\). The surviving test establishes pivot availability on the tested range. The reduced system still needs an induction invariant.

### Inertia and signed moments

9. **DEAD — Represent the moments by a finite signed real measure on \([-1,1]\).** Such a representation would force the even moments to converge to \(\mu(\{-1,1\})\) by dominated convergence with respect to total variation. **Test (under 1 s):** for \(1\le t\le12\), the two even-index subsequences \(a_{2^t}\) and \(a_{3\cdot2^t}\) were constantly \(2\) and \(1\), respectively. The substitution proves both identities for every \(t\ge1\): the first-child map fixes \(2\) and sends \(3\) to the fixed letter \(1\). This rules out the proposed representation.

10. **DEAD — Force one positive and one negative eigenvalue per two-degree extension.** The proposed inertia induction would use interlacing and show that the new two-dimensional Schur complement has signature \((1,1)\). **Test (0.71 s shared with 9):** exact rational congruence on 896 comparisons with \(1\le n\le14,\ 0\le k<64\). There were 269 failures. Already at \(k=0\), the inertia changes from \((1,0,0)\) at order \(1\) to \((1,2,0)\) at order \(3\), with \(H_3(0)=3\).

The prime band, parity-pivot rules, and finite test ranges are choices made for this round. The pair-collision inequality is the surviving test with an exhaustive offset domain at each tested order. Its open step is a uniform bound over orders. The Schur identity holds at every order, with the valuation of its residual determinant left to control.

Test programs and raw results: [primes.cpp](/data/scratch/s9codex_1206c/shallit9_round3/primes.cpp), [primes.log](/data/scratch/s9codex_1206c/shallit9_round3/primes.log), [exact.py](/data/scratch/s9codex_1206c/shallit9_round3/exact.py), [exact.log](/data/scratch/s9codex_1206c/shallit9_round3/exact.log).
