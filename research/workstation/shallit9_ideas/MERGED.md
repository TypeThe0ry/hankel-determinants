# Shallit9 idea proposals — merged, ranked (unverified; proposals only)
Sources: codex.md (codex-cli 0.174), deepseek.md (opencode/deepseek-v4.1-flash-free). Plausibility = model's own estimate; my comments in [].

1. [Codex#1, 23] Square-class separation across shifts. First singular order => U=H_n(k), V=H_n(k+1), W=H_n(k+2) nonzero with UW a perfect square (Desnanot–Jacobi: H_{n+1}(k)H_{n-1}(k+2)=UW-V^2). Show UW never a square / Jacobi-symbol obstruction. Test: all legal-pair windows from mu^10, n=14..256, check isqrt(UW)^2==UW. Caveat from Codex: fails at n=10 (H_10(39)=H_10(41)=-11341). [Cheapest decisive test; do first.]
2. [DS#3, 22] Almost-periodic Hankel operator / Fredholm index: det M(zeta), det(M(zeta)-I) over 2^N-th roots of unity, 4x4 Mahler matrix. Kill if any singular. [Cheap; theory (finite sections of non-continuous symbol) likely too weak.]
3. [DS#2, 22] x-adic Newton polygon of Padé error E_n=Q_nF_k-P_n under x->x^2; need unique lowest edge, order exactly 2n. Test n<=20,k<=4. [Contradicts "no dominant term" risk.]
4. [DS#1, 28 self-rated] Height/Northcott on Padé state in fixed P^N. Test: span dim of Q_n coefficient vectors vs n. [Likely killed immediately: Q_n has degree n, so no fixed-dim state; I rate lower.]
5. [Codex#2, 15] Integer-eigenvalue exclusion of zero-diagonal Toeplitz D=T-cI: show charpoly has no rational root via gcd(chi_D, X^p-X)=1 mod some p. Test n in {16..64}, k<=128, p<=97.
6. [DS#4, 18] Return-word (unimodular) triangularization U H U^T. Test n<=12. [DS's own probes: Walsh and suffix-array bases not triangular.]
7. [Codex#3, 11] Exclude rational-approximant strip at large real base B (convergents of F_k(1/B)); Farey certificate.
8. [DS#5, 12] q-deformed determinant factorization into cyclotomics; expected to die at n<=6.
9. [Codex#4, 8] Sparse integer elimination via synchronized residues mod 2^r (R_i-R_{i-d}). Test pivot/fill at n=128..512.
10. [Codex#5, 4] Root-interpolation Cauchy/diagonal-dominance certificate. Likely dead.

DeepSeek calibration probes (self-reported, unchecked): no small prime divides all H_n(k); Walsh-Hadamard transform W H W dense (219/256 nonzero at n=16); suffix-array ordering not triangular; no product-preserving sign-reversing involution; 2-kernel of k->H_n(k) does not collapse (127/127 distinct at n=5,6).
Codex note: indexing in its source (Shallit talk) is a_{2t-1}=f(a_t), a_{2t}=g(a_t) (1-based); task statement uses 0/1-parity form — check offset before using Codex's test windows.
Recommended order: run #1, #2, #4's kill test (all minutes), then #3.
