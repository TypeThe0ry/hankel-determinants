Current: Shallit Problem 9 / all four tests run / the three-phase \(\mathbb F_2\) growth law survived every holdout.

The \(\mathbb F_2\) sweep reached degree **77** at denominator degree \(n\le1024\). A gap formula at offsets near powers of two then predicted degree **37,453** at \(k=262142\). Polynomial Euclid and an independent Berlekamp–Massey implementation both recovered the predicted endpoints. The universal large-prime claim failed, as did the tested popcount bounds and simple ratio identities.

## 1. Modular degree growth

I use \(n\) for the **ending** denominator degree of a quotient. If the preceding denominator degree is \(s\), the quotient has degree \(d=n-s\). The sweep covered every \(k<2^{14}\). The log fit is ordinary least squares on the running maxima at \(N=2^j\), \(j=0,\ldots,10\).

| \(p\) | Max through \(N=512,1024,2048,4096\) | All maximizing \((n,k)\) through \(N=1024\) | Slope vs. \(\log_2 N\) | \(R^2\) |
|---:|:---|:---|---:|---:|
| 2 | 41, **77**, 147, 295 | \((552,510),(552,12798)\) | 5.864 | .736 |
| 3 | 13, **13**, 14, 15 | \((508,11996),(845,7765),(845,12885),(1021,2117),(1021,13381)\) | 1.364 | .971 |
| 5 | 9, **10**, 10, 11 | \((865,412),(960,11323)\) | 1.000 | .862 |
| 7 | 8, **9**, 9, 9 | \((592,3289),(592,14553)\) | .873 | .968 |
| 11 | 7, **7**, 8, 8 | \(n=266:\ k=236,6380,10476,12524\). \(n=267:\ k=2862,4910,9006,14126\) | .645 | .962 |
| 13 | 7, **7**, 7, 7 | \(n=326:\ k=2739,4787,8883,14003\). \(n=438:\ k=211,12499\) | .600 | .939 |

If the cutoff is on the **starting** degree \(s\le1024\), the \(\mathbb F_2\) maximum is **147**, with \((s,n)=(951,1098)\) at \(k=1024,15360\). The other five maxima are unchanged. The two truncation lengths agreed at every shared index. The \(\mathbb F_2\) log fit predicts roughly 55 and 60 at the two larger cutoffs, where the sweep gives 147 and 295. The odd-prime results remain compatible with slow growth over this range. [All maxima](/data/scratch/s9codex_1206f/shallit9/maxima.tsv) · [Fits and both cutoff conventions](/data/scratch/s9codex_1206f/shallit9/modular_analysis.txt)

**Alive — a three-phase \(\mathbb F_2\) family.** Put \(T=2^m\) and \(q=\lfloor T/14\rfloor\). The following formulas matched a quotient gap for every tested \(m=9,\ldots,18\).

| \(m\bmod 3\) | Offset \(k\) | Start \(s\) | End \(n\) | Degree \(d\) |
|---:|---:|---:|---:|---:|
| 0 | \(T-2\) | \(T-q-1\) | \(T+q+4\) | \(2q+5\) |
| 1 | \(T\) | \(T-q\) | \(T+q+1\) | \(2q+1\) |
| 2 | \(T\) | \(T-q-1\) | \(T+q+2\) | \(2q+3\) |

The three holdout degrees were **9,363**, **18,727**, and **37,453**. In wall coordinates \((n,c)\) with \(c=k+n-1\), I also verified the complete zero squares and nonzero side frames of sizes **76, 146, and 294** at \(m=9,10,11\). Proving that the substitution propagates these framed squares from \(m\) to \(m+3\) would establish a linear-growth subsequence with \(d/n\to2/15\). The induction remains open. [Holdout predictions](/data/scratch/s9codex_1206f/shallit9/holdout.log) · [Independent verification](/data/scratch/s9codex_1206f/shallit9/binary_bm.log)

**Dead — a single residue class for every sufficiently large gap near the record.** At \(p=2,n=552\), \(k=509\) gives degree 76 and \(k=510\) gives 77. Thus even parity fails as a necessary condition for \(d\ge76\). For \(p=3,5\), both parities occur at the maximum itself. Suffix sets still show concentration. For \(\mathbb F_2\) and \(d\ge75\), the lower half of the offset grid yielded five residues mod 512, and those five covered all five high-degree offsets in the upper half. This is consistent with the square geometry and its repeated placements. [Suffix tests](/data/scratch/s9codex_1206f/shallit9/suffixes.tsv)

## 2. \(p\)-adic Euclid coefficients

**Dead — bounded precision at the tested scales and small popcount bounds.** I computed the exact leading-coefficient valuations of the ordinary rational Euclid quotients for the full \(1024\times16384\) grid, and full quotient content through \(n=64\). Full content is the minimum valuation among the quotient coefficients. Direct rational Euclid cross-checked both quantities at ten offsets.

| \(p\) | Leading valuation range through \(n=1024\) | Minimum full content through \(n=64\) |
|---:|---:|---:|
| 2 | \([-1916,1912]\) | \(-148\) |
| 3 | \([-432,431]\) | \(-88\) |
| 5 | \([-264,263]\) | \(-60\) |
| 7 | \([-221,223]\) | \(-42\) |
| 11 | \([-172,172]\) | \(-44\) |
| 13 | \([-172,172]\) | \(-32\) |

At \((n,k)=(1024,16)\), both binary popcounts are one, yet \(v_2(\operatorname{lc} b_n)=-253\), so the full content is at most \(-253\). At \((1024,1)\), the leading valuation is \(+795\) with the same popcount pair. Over \(\mathbb Z\), ordinary Euclid already leaves the ring at \(k=1\), where \(b_1=x/2-1/2\). These tests rule out small bounds based on popcount and leave bounds using richer digit information open. [Valuation results](/data/scratch/s9codex_1206f/shallit9/valuation_analysis.txt)

## 3. Prime factors of \(H_n(k)\)

**Dead — the universal claim \(P^+(|H_n(k)|)>2n+1\).** For example,
\[
H_{19}(2)=83{,}891{,}456=2^8\cdot11\cdot31^3,
\qquad 31<39.
\]
An exact primorial-gcd screen tested all **16,777,216** entries through \(n=1024\). Every determinant was nonzero. The large-prime condition failed at **84,015** positions, counting units, and the last failures were **64 positions at \(n=19\)**. The eventual version starting at \(n=20\) survived the tested grid.

Complete prime factorizations cover **655,360 positions**, all \(k<2^{14}\) through \(n=40\). The full factorizations stop there within the time budget. Above row 40 the gcd screen decides the threshold condition without factoring the remaining cofactors. From \(n=8\) to \(n=40\), the median bit length of the largest prime rose from **7 to 42**, and the mean number of distinct primes rose from **2.06 to 4.14**. [Per-position factors and statistics](/data/scratch/s9codex_1206f/shallit9/factor_by_position.tsv) · [Per-row statistics](/data/scratch/s9codex_1206f/shallit9/factor_by_n.tsv)

## 4. Hankel ratios

**Dead — integrality, universal coprimality, and simple dyadic equality.** I tested \(H_n(k)/H_{n-1}(k+\delta)\) for \(\delta=0,1,2\), at 64 offsets per row through \(n=1024\). At \((n,k)=(4,0)\) the three ratios are \(2/3,-2/5,2/5\). At \(n=1024\), their median reduced denominator lengths are **3099, 3099, and 3100 bits**. Coprimality fails even at \(n=2\). The numerator and denominator are \((-2,2)\) at \(k=0\) for shifts 1 and 2, and \((8,4)\) at \(k=1799\) for shift 0. Comparing absolute ratios under \((n,k)\mapsto(2n,2k+e)\) gave 330 matches out of 155,629 for \((\delta,e)=(0,0)\) and zero for each of the other five choices. [Ratio profiles](/data/scratch/s9codex_1206f/shallit9/factor_ratio_analysis.txt) · [Dyadic tests](/data/scratch/s9codex_1206f/shallit9/ratio_dyadic.log)

All programs and outputs are under `/data/scratch/s9codex_1206f/shallit9`, with at most eight CPU threads used. The exact sweep took 184 seconds, the extended six-prime sweep 56 seconds, and the independent large-gap check 21 seconds. [Reproduction script](/data/scratch/s9codex_1206f/shallit9/run.sh) · [Methods and file layouts](/data/scratch/s9codex_1206f/shallit9/README.md)
