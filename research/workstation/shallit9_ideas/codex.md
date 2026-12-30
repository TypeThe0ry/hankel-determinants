I use Shallit’s morphic word \(12232314\ldots\). With one-based indexing, the recurrence is \(a_{2t-1}=f(a_t)\), \(a_{2t}=g(a_t)\). The displayed recurrence in the question uses the zero-based child indices. ([cs.uwaterloo.ca](https://cs.uwaterloo.ca/~shallit/Talks/bc4.pdf))

## 1. Square-class separation in the number wall

**Mechanism**

- Write \(U=H_n(k)\), \(V=H_n(k+1)\), and \(W=H_n(k+2)\).
- Desnanot–Jacobi gives \(H_{n+1}(k)H_{n-1}(k+2)=UW-V^2\).
- At the first singular order, \(U,V,W\) are nonzero and \(UW\) must be a positive integer square.
- Prove the stronger statement that \(UW\) is never a square above a fixed cutoff. This would rule out the first singular order using the known finite range.
- A possible arithmetic certificate is a negative Jacobi symbol \((UW/m)\) for an odd modulus built from \(U,V,W\). Moduli built from \(U\pm W\) and \(V\) let reciprocity replace a search for prime factors.

**Distinction.** The proposed invariant is a square-class obstruction across shifts. The determinant identity is exact for every window. The strategy uses neither a periodic complement nor a bound on the valuation at a fixed prime.

**First computational test.** Generate \(\mu^{10}(xy)\) for each legal adjacent pair \(xy\), found by closing the pair set under substitution starting from \(12\). These words cover all factors of length at most \(513\). Generate determinant rows by integer condensation and test `P >= 0 and isqrt(P)**2 == P` for \(P=UW\), \(14\le n\le256\), across every window. The cutoff matters: \(H_{10}(39)=H_{10}(41)=-11341\), so the square exclusion fails at order 10. A square in the test range kills the proposed cutoff. If none occurs, record how often the odd parts of the nonzero numbers \(U+W,U-W,V,V\pm1,U+W\pm2V\) supply a negative Jacobi symbol. High coverage would identify a more specific theorem to try to prove.

**Plausibility:** 23/100.

## 2. Exclude integer eigenvalues after deleting the central antidiagonal

**Mechanism**

- Reverse the columns of the Hankel matrix to obtain the Toeplitz matrix \(T_{ij}=a_{k+n-1+i-j}\).
- Set \(c=a_{k+n-1}\) and \(D=T-cI\). The question is whether \(-c\) is an eigenvalue of the zero-diagonal matrix \(D\).
- Aim to prove the stronger statement that \(\chi_D\) has no linear factor over \(\mathbb Q\) for sufficiently large orders.
- A prime for which \(\gcd(\chi_D(X),X^p-X)=1\) in \(\mathbb F_p[X]\) certifies the absence of *every* integer eigenvalue at once.
- Seek a uniform supply of such primes from the substitution structure of the two off-diagonal words. A proof could also combine factor-degree patterns across primes to certify irreducibility.

**Distinction.** Varying the central antidiagonal changes the original matrix by a full-rank matrix. The proposed certificate concerns factorization of a degree-\(n\) polynomial, rather than a rank-one affine root or valuations of \(H_n(k)\).

**First computational test.** In Sage, take \(n\in\{16,24,32,48,64\}\) and \(1\le k\le128\). Compute `D.charpoly()` modulo primes \(p\le97\) and run the gcd test. For uncovered windows, factor \(\chi_D\) over \(\mathbb Z\). An integer root kills the stronger statement at that order. A root-free integer factorization with no witness among the tested primes kills only the small-prime cover for that window. Record the least witnessing prime and group the results by \(k\bmod 2^{\lfloor\log_2 n\rfloor}\). Repeated patterns across orders would give the proof search something specific to explain.

**Plausibility:** 15/100.

## 3. Exclude a strip of rational approximants at a large real base

**Mechanism**

- At the first singular order \(n\), a cofactor kernel vector gives \(Q\in\mathbb Z[z]\) with \(\deg Q<n\), height at most \(M=(4n)^n\), and \(Q(0)\ne0\). Otherwise the equations would already give a kernel at order \(n-1\).
- For \(F_k(z)=\sum_{j\ge0}a_{k+j}z^j\), the kernel equations give \(QF_k-P=O(z^{2n-1})\) with \(\deg P\le n-2\).
- Set \(B=(64nM^2)^2\) and \(\xi=F_k(1/B)\). Evaluation produces integers \(p,q\), after a common sign change if needed, satisfying
  \[
  \tfrac12 B^{n-1}\le q\le2MB^{n-1},
  \qquad |q\xi-p|\le8nM B^{-n}.
  \]
- The product of the two upper bounds is below \(1/2\), so the reduced fraction \(p/q\) must be a convergent of \(\xi\).
- Try to exclude this strip uniformly using Farey neighbors built by repeating or truncating substituted blocks. The target is a finite denominator interval, where an asymptotic irrationality exponent alone gives too little information.

**Distinction.** The proposed proof works with real rational approximants and explicit denominator ranges. It does not require a regular formal J-fraction or a bound on the growth of Hankel determinants.

**First computational test.** For \(16\le n\le32\) and \(1\le k\le32\), enclose \(\xi\) using \(4n\) base-\(B\) digits and the geometric tail bound. Enumerate real convergents \(u/v\) up to \(v=2MB^{n-1}\) using exact rational endpoints. For each one, test the smallest multiplier \(m\ge1\) that puts \(mv\) in the denominator interval, if one exists. Check whether \(m|v\xi-u|\le8nM B^{-n}\), refining the enclosure when needed. A qualifying fraction kills the strip-exclusion claim for that window even if the Hankel matrix is nonsingular. Consistently empty strips justify looking for a uniform Farey certificate.

**Plausibility:** 11/100.

## 4. Use substitution coincidences to obtain sparse integer elimination

**Mechanism**

- Choose \(d=2^r\). A residue \(\ell\bmod d\) is synchronized if all four words \(\mu^r(x)\) agree at position \(\ell\).
- At a synchronized residue, \(a_{t+d}-a_t=0\) whenever \(t-1\equiv\ell\bmod d\), regardless of which parent letters occur.
- Apply the unimodular row operation \(R_i\mapsto R_i-R_{i-d}\) for \(i\ge d\), using the original rows on the right, and do the same to columns.
- The interior entries become second differences supported on the nonsynchronized residue classes. The first \(d\) rows and columns are the boundary.
- Seek an explicit order of unit pivots that exploits these forced zeros, controls fill, and leaves a bounded residual matrix whose nonsingularity can be certified separately.

**Distinction.** This uses exact zeros at a stride selected from the window size and preserves the determinant by integer operations. It does not split the determinant into smaller Hankel determinants or require a fixed finite-state invariant.

**First computational test.** For \(n\in\{128,256,512\}\) and \(1\le k\le32\), take \(d\) to be the largest power of two at most \(\sqrt n\). On the transformed integer matrix, repeatedly take a \(\pm1\) pivot minimizing \((s_{\rm row}-1)(s_{\rm col}-1)\), with lexicographic ties and support sizes \(s\) measured in the current matrix. Record the remaining core size and peak fill, then compute the core determinant exactly. Preset a gate of a core of size at most \(16\) and peak fill at most twice the initial nonzero count. A large stalled core or near-dense fill kills this pivot rule as a uniform sparse mechanism. Uniform passage identifies pivot configurations worth deriving directly from the substitution.

**Plausibility:** 8/100.

## 5. Certify separated interpolation on two sets of window roots

**Mechanism**

- Put \(S(z)=\sum_{j=0}^{2n-2}a_{k+j}z^j\) and \(L=2n-1\).
- Singularity gives a nonzero \(Q\) of degree at most \(n-1\) with \(S Q=U+z^L V\) and \(\deg U,\deg V\le n-2\).
- For simple roots, partition the roots of \(S\) into \(x_1,\ldots,x_{n-1}\) and \(y_1,\ldots,y_{n-1}\). Interpolate at the \(y_j\) and evaluate at the \(x_i\).
- Up to invertible diagonal factors, the resulting matrix acting on the values of \(V\) is
  \[
  K_{ij}=\frac{1-(x_i/y_j)^L}{1-x_i/y_j}.
  \]
- Seek a partition for which \(K\), or its Cauchy-preconditioned version \(C^{-1}K\) with \(C_{ij}=(1-x_i/y_j)^{-1}\), has a scaled diagonal-dominance certificate. This would force \(U=V=0\). Multiple roots would require confluent interpolation.

**Distinction.** The proposed certificate uses root placement and a comparison matrix for a single aperiodic window. It requires neither a dominant term in the Toeplitz root formula nor a determinant-magnitude bound. ([arxiv.org](https://arxiv.org/abs/1208.5607?utm_source=openai))

**First computational test.** For \(n=8,10\) and \(1\le k\le4\), compute the roots in Sage and enumerate all balanced partitions. For \(K\) and \(C^{-1}K\), use a maximum-product matching of entry magnitudes to choose the candidate diagonal. Form the nonnegative matrix \(E_{ij}=|A_{ij}/A_{ii}|\) off the diagonal with \(E_{ii}=0\). The certificate is \(\rho(E)<1\). Confirm numerical successes with ball arithmetic by finding a positive vector \(d\) with \(Ed<d\). If every partition fails for a simple-root window, discard this diagonal-dominance criterion as stated. A multiple root flags the need for the confluent version.

**Plausibility:** 4/100.

**Ranking:** 1. Square-class separation → 2. Integer eigenvalue exclusion → 3. Rational approximation strip → 4. Sparse integer elimination → 5. Root interpolation.
