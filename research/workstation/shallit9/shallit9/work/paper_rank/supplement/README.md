# Supplement: a linear rank bound for the Hankel matrices of Shallit's 4-letter morphic sequence

This archive reproduces every computed number in the paper. All files are in one flat folder.

## Requirements

- `g++` (C++17) with GMP (`libgmp-dev`) and OpenMP, for the two base-case programs.
- `gcc` with OpenMP, for `cert_eval.c`.
- Python 3 with `numpy` and `python-flint` (version 0.6 or later), for `cert_coeff.py` and `constants.py`.

Build:

```
g++ -O3 -march=native -fopenmp -std=c++17 base_condensation.cpp -o base_condensation -lgmp
g++ -O3 -march=native -fopenmp -std=c++17 base_qd.cpp -o base_qd -lgmp
gcc -O3 -march=native cert_eval.c -o cert_eval
```

Runtimes below were measured on a 2 x 24-core AMD EPYC 7402 machine that was also running other jobs, so they are upper bounds.

## Files

| File | Purpose | Paper |
|---|---|---|
| `base_condensation.cpp` | Base case, method 1: H_n(k) != 0 for all n <= 131072 and all k, by Desnanot-Jacobi condensation modulo primes on the finitely many distinct windows | Theorem 1.1(1) |
| `base_qd.cpp` | Base case, method 2: the same statement by an independent quotient-difference recursion | Theorem 1.1(1) |
| `cert_eval.c` | Template certificate, evaluation method (points of x^b = r^b in F_p, p = 2013265921) | Table 1 |
| `cert_coeff.py` | Template certificate, coefficient method (polynomials in F_p[x]/(x^b - t0), p = 2^61 - 1) | Table 1 |
| `constants.py` | The rank bound rho(n) and all constants derived from it | Theorem 1.1(2),(3), Corollary 1.2 |
| `constants_check.py` | Separately written check of the same constants; evaluates rho(n) at every n with 131072 < n < 2^19 | Theorem 1.1(2),(3), Corollary 1.2 |
| `expected_*.txt` | Output of each command below, from a clean rerun | |

## Reproducing each number

### Theorem 1.1(1): base case n <= 131072

```
mkdir out_cond && ./base_condensation 131072 48 8 out_cond
mkdir out_qd   && ./base_qd 131072 48 out_qd
```

The arguments are N, threads, (strips,) output directory. Both programs must end with `certified_N=131072` and report `candidate_cells=309237645312`. Expected output: `expected_base_condensation.txt`, `expected_base_qd.txt`. Runtime: `base_condensation` took 767 s with 72 threads on an otherwise idle machine and 1792 s with 48 threads on a heavily loaded one; `base_qd` took 332 s with 32 threads on an idle machine and 2481 s with 48 threads on the loaded one.

### Table 1: template certificates

```
./cert_eval b e r          # r = 7 and r = 13 for each row
python3 cert_coeff.py b e 2
```

for (b, e) = (16,4), (32,6), (64,9), (128,14), (256,21), (512,30), (1024,43), (2048,62), (4096,88), (8192,126), (16384,179). Each line must end in `rank L ok`, with L = (e+1)(e+2)/2. The evaluation method takes from under a second to about 11 minutes per row for b <= 8192 and about 23 minutes for (16384,179). The coefficient method takes seconds to minutes for b <= 2048, about 20 minutes for (4096,88), about 2 hours for (8192,126), and about 12.7 hours for (16384,179) (single-threaded, on a loaded machine).

Controls (they must report a deficient rank):

```
./cert_eval 64 10 7               # L = 66 > b = 64, rank 64
python3 cert_coeff.py 64 10 2     # rank 64
./cert_eval 256 21 7 plant        # F replaced by E, rank 22
```

Expected output: `expected_templates_eval.txt`, `expected_templates_coeff.txt`.

Note on (16384,179): its expected outputs (`expected_templates_eval.txt`, `expected_templates_coeff.txt`, last data rows) come from the original runs. The evaluation method (`cert_eval`) was rerun from this folder with r = 7 and r = 13 and reported full rank both times. The coefficient-method row comes from the original run of a script with the same `run` function as `cert_coeff.py` (45789 s); a rerun of `cert_coeff.py 16384 179 2` from this folder was started but was interrupted on a heavily loaded machine before it finished, so that one row has not been reproduced from this folder.

### Theorem 1.1(2) and Corollary 1.2

```
python3 constants.py ratio       # 16112/26227 = 0.614329 at n = 131135        (about 3 s)
python3 constants.py allorders   # 143098/65541 = 2.183336 at n = 208639       (about 20 s)
python3 constants.py tail        # block bound 2.11606 for all m >= 19          (about 2 min)
```

`ratio` gives the bound rho(n) >= 16112/26227 n (Theorem 1.1(2); note 16112/26227 = 80560/131135). `allorders` and `tail` together give the gap constant 143098/65541 of Corollary 1.2: `allorders` covers 131072 < n < 2^19 exactly, `tail` bounds every dyadic block [2^m, 2^(m+1)) with m >= 19.

### Theorem 1.1(3) and the constant 1.0518

```
python3 constants.py large 48 108    # min 0.97480 at m = 48, gap constant 1.05170   (about 1 s)
```

For blocks m >= 109 the bound is inherited from block m - 39, as explained in the proof.

### Second program for the constants

```
python3 constants_check.py     # about 10 s
```

Expected output (`expected_constants_check.txt`):

```
ratio check: min rho_shift/n = 16112/26227 = 0.614329 at n = 131135, rho = 80560
allorders check: sup 2n/max(BASE,rho)-1 = 143098/65541 = 2.183336 at n = 208639, bound 131082
tail check: max over m=19..90 of 2/(block ratio) - 1 = 2.10021
large check: min over m=48..108 of block ratio = 0.97480 at m=48, gap 1.05170
```

The tail value 2.10021 is smaller than the 2.11606 of `constants.py` because `constants.py` skips parameter choices with more than 5000 steps in a block. Both are below 143098/65541.

Expected output of `constants.py`: `expected_constants.txt`.

## Checks of the results

- Both base-case programs work modulo primes; a nonzero residue proves the integer determinant nonzero.
- A template is accepted only when both certificate methods report full rank.
- The controls show that each certificate program reports a deficient rank when one is present.
