Current: Shallit Problem 9 / ten screens completed / fixed-prime cover alive

**One strategy survived.** Every \(H_n(k)\) with \(1\le n\le512\) and **every** \(k\ge0\) was certified nonzero modulo at least one prime in \(\{2,3,5,7,11,13,17,19\}\). All ten screens ran in **34.6 seconds on one thread**. A DEAD result below falsifies the stated proof hypothesis.

| # | Proof strategy and falsification test | Result |
|---|---|---|
| 1 | **Fixed-prime cover.** Prove that the modular zero sets have empty intersection for a fixed prime set. Compute the exact number wall and look for a determinant divisible by every prime through 31. | **ALIVE.** All \(k\) through order \(512\), via 4,718,592 representative checks. The largest prime needed was 19. At \((197,3)\), every smaller prime divides \(H\), and \(H\equiv1\pmod{19}\). |
| 2 | **First 3-adic lift on the kernel.** Eliminate unit pivots modulo 9. If the residual Schur block is \(S\), prove \(S/3\) is invertible mod 3. This would give \(v_3(H)=\operatorname{corank}_{\mathbf F_3}A\) and allows the valuation to grow with the corank. | **DEAD.** At \((3,5)\), the corank is 1, \(S/3\equiv[0]\pmod3\), and \(H=-27\). |
| 3 | **Finite-context sign rule for condensation.** When \(pr>0\), use \(n,k\bmod4\), the first and last three letters, and the four lower determinant signs to decide the sign of \(pr-q^2\). Here \(p,q,r\) are the three adjacent order-\(n-1\) determinants. Hash contexts and look for opposite outcomes. | **DEAD.** \((5,87)\) and \((5,95)\) have identical contexts and give numerators \(-175\) and \(115\). |
| 4 | **Quantitative inverse bound.** Seek an archimedean estimate \(\|A^{-1}\|_F\le10n^2\), equivalent to a uniform bound on the squared norms of the solutions to the coordinate right-hand sides. Compute the inverse by fraction-free elimination. | **DEAD.** At \((7,184)\), the Frobenius norm is about \(1086.4\) against a bound of \(490\). A single inverse column already has squared norm \(410760>490^2\), so the same bound also fails for the operator norm. |
| 5 | **Unimodular congruence to a small core.** Strip principal \(1\times1\) or \(2\times2\) pivots of determinant \(\pm1\) by integer congruence, then classify cores of order at most eight. Test the greedy pivot rule, scanning scalar pivots first and pairs in lexicographic order. | **DEAD.** At \((9,1)\), there is no permitted first pivot. The order-nine core has determinant \(3998\). |
| 6 | **One-letter rational-root obstruction.** Replace every occurrence of \(t\in\{2,3,4\}\) by \(x\). Interpolate the determinant polynomial, remove its content and the initial power of \(x\), then require the remaining constant coefficient to be indivisible by \(t\) for at least one letter. | **DEAD.** At \((4,30)\), the three primitive constant coefficients are \(18,-66,52\). Each is divisible by its corresponding letter, and \(H=12\). |
| 7 | **Rank-one translation via the integer-root test.** Adding \(t\) to every entry gives \(\det(A+t\mathbf1\mathbf1^\mathsf T)=d+ct\). Seek an arithmetic proof that this affine polynomial has no integer root for \(n\ge8\). Compute \(d,c\) from two determinants. | **DEAD.** At \((8,186)\), the polynomial is \(54+27t\). Translation by \(-2\) is singular. |
| 8 | **Opposite cofactor signs on sparse probes.** A singular symmetric matrix has an adjugate of rank at most one, so its adjugate quadratic form cannot take both signs. Test the probes \(e_i\) and \(e_i\pm e_{i+1}\). | **DEAD.** At \((4,15)\), \(H=7\) and the probe values range from \(-49\) to \(-2\). Even allowing all pairs gives only negative values. |
| 9 | **Krylov spanning by walk vectors.** Prove \(Ae_0,A^2e_0,\ldots,A^ne_0\) span \(\mathbb Q^n\). Each vector lies in \(\operatorname{im}A\). Test the span modulo small primes, with exact elimination when the modular tests fail. | **DEAD.** At \((3,0)\), \((0,1,-1)\) is an eigenvector orthogonal to every walk vector. The Krylov determinant is zero and \(H=3\). |
| 10 | **Characteristic-polynomial irreducibility.** Use modular factor degrees to exclude every proper rational factor degree. Irreducibility in degree at least two would exclude a factor \(x\). Test the degree sieve and check surviving integer roots exactly. | **DEAD.** At \((4,4)\), the characteristic polynomial is \((x+4)(x-10)(x^2-2)\). |

The all-shift check in **#1** uses an exact reduction. The nine legal adjacent letter pairs form a closed set under taking substituted boundary pairs. Every factor of length at most \(1023\) lies in two consecutive level-10 substitution blocks of length \(1024\). For each legal pair, the program checked every starting offset in its first block and every order through \(512\).

For the unbounded prime-cover proof, start with the intersection of the mod-2 and mod-3 zero sets. The remaining work is to find and certify transitions for that joint set, including across the growing mod-3 windows, and show that the other primes eliminate every reachable joint-zero case.

[Python test program](/data/scratch/s9codex_1206/shallit9_tests.py) · [Run log](/data/scratch/s9codex_1206/shallit9_results.txt)

```bash
cd /data/scratch/s9codex_1206
python3 -B shallit9_tests.py        # all ten screens
python3 -B shallit9_tests.py 1      # prime cover only
```
