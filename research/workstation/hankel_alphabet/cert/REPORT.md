# Automatic number-wall certificates for (S3), (S11): result 2026-12-19

Status: NOT PROVED. The plain 2D 2-kernel does not close below 10^6 states for either wall, so I stopped as the brief says.

## Facts checked
- A_{2l+1} = (-1)^l mod 3 and A_{2l} = 4(-1)^l mod 11 hold for j < 65536 (facts.py). Both follow from the slot table, since columns pos 1,3 / pos 0,2 are constant mod 3 / mod 11 up to sign.
- Equivalence: det(order 2m, shift 2s+1 of A) = ±N(W_{f+i}(m,s)) mod 3, and 9^m·det(order 2m, shift 2s of A) = ±N(W_{g+i}(m,s)) mod 11. Checked for m ≤ 11, s < 60 (equiv.py), 0 mismatches.

## Walls
- F_9 wall of f+i: zero-free on 16384 rows × 16384 columns (cross rule, no division by zero; 37 s).
- F_121 wall of g+i: zero-free on 16384 × 16384 (40 s).

## Kernel (exact values; LSB-first; states = subarrays W(2^e n+a, 2^e k+b), compared on a 16×16 sample)
Distinct samples imply distinct kernel elements, so these counts are rigorous lower bounds for the minimal kernel size.

| depth e | F_9 new states | F_121 new states |
| --- | --- | --- |
| 1..6 | 4, 16, 64, 256, 1022, 4087 | 4^e exactly |
| 7 | 16081 | 16384 |
| 8 | 61188 | 65536 |
| 9 | 215720 | 262144 |
| 10 | 674854 | 1048576 |
| total | ≥ 973,293 (ratio still ×3.1 per level) | ≥ 1,398,101 (every subarray distinct) |

Also tried, all with 4^e growth to depth 7 (4096×32768 window):
- sheared coordinates v = k + c·n + d, for c ∈ {1, -1, 2} and d ∈ {-2..2};
- derived arrays: the norm W^4, W^2, the ratios W(n,k+1)/W(n,k) and W(n+1,k)/W(n,k), and the cross ratio W(n,k)W(n,k+2)/W(n,k+1)^2;
- the column W(n,0) on its own (1D kernel not closed, 253 states at depth 7).

Gauge factors that keep the cross rule are α^{a0 k + a1(nk+n^2) + b1 n + b0}, which is automatic, so they cannot rescue this. Block codings are the same automata in a different base, so they cannot either. The kernel code closes correctly (46 states) on a known 2-automatic test array.

## Feasibility probe (no proof claimed)
H_i(n) mod 9 for odd i (and mod 121 for even i), i/2 < 4096, n ≤ 256, by mod-p^2 elimination with 2×2 block pivots (probe.c):
- zero-free, never stuck;
- kernel growth is 4^e to depth 5-6 for sample sizes 4 and 8, including even orders only.

No sign of automaticity at these sizes.

## Files
cert/defs.py, facts.py, equiv.py, kernel.py, kernel2.py, kernel3.py, big.py, probe.c, probe_kernel.py, logs big_p3.log, big_p11.log. No certificate or verifier was produced, because nothing closed.
