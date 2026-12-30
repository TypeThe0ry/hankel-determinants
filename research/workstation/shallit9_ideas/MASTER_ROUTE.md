# Merged route after M1898

Shallit Open Problem 9 remains open. No verified zero or full proof is available.

The latest completed non-M branch rounds in PLEDGER are C1896 and A1894. A1896 reports additional 2-adic work on corners and content of adjacent minors. Its core extension covers every placement with at most 193 extra letters around a dyadic square, conditional on the cited C1892 certificate. It has no general mixed-factor result. Its recorded component proofs await review. A1894 proves, as a component claim pending review, independence within either parity at every length and shift. This materially supersedes the finite-only single-parity statement in M1895. Its mixed-parity analysis gives conditions on binary reductions, but no exclusion of a general mixed kernel.

M1895's two-interval theorem remains the best general mixed-support result in this branch. It treats two cyclic intervals of s/128+1 residues for dyadic s>=512 when n>=2s, via an exact eight-column rank increment and a common filter. A1894 applies parity decomposition to special kernels, while C1896 extends special square cases. These do not combine to cover support spread among three or more residue arcs. The proposed three-arc argument at offsets 0,s/4,s/2 remains untested in this round. Local separation on only two quarter-tiles has 12 type coefficients but 8 coordinates, so that naive separation cannot work. The next attempt must couple consecutive quarter-tiles and boundary partial blocks, then calculate the exact nullspace.

C1892's reported all-shift modular scan through order 65536 and the short-order exact checks remain finite evidence, not a proof. The long scan was not rerun here. A1894's exact checks corroborate its reductions but do not establish the mixed case. No independent adversarial review was performed in this merge.

## Status

- Proved component claims, pending independent review: M1891 one-arc independence; M1895 two-arc independence; A1894 single-parity independence; C1896 bounded near-square extension.
- Exact finite: cited rank increments and local checks in M1895; branch-reported scans and tests as described in their reports.
- Observed or conditional: C1896's doubling patterns and dependencies on earlier certificates.
- Open: a kernel with general mixed support across multiple arcs, and any complete proof or counterexample.
