# Supplement to "The singular Hankel matrices of the shifted sum of digits in every base"
Requirements: Python 3.12 (run with 3.12.16) and python-flint 0.9.0; Walnut 8.0-alpha (commit c3343cd54d753f6ecc741a92b8ef475f6a5031ea) for walnut/. Run each script from its own directory.

All proofs are given in full in the paper; the Walnut runs give an additional machine proof of one lemma for b=4,5,6. The Python files are independent checks only.

## Machine proofs (Walnut 8.0-alpha, git commit c3343cd54d753f6ecc741a92b8ef475f6a5031ea)
- `walnut/gen_book.py b` writes `bookB<b>.txt`: Lemma 7.1 (bookkeeping) for the fixed base b, one statement per residue pair (tau, rho), plus the statement HH(n, n+k) for the residues not in the table.
- Run: copy `bookB<b>.txt` into Walnut's `Command Files/` and type `load bookB<b>.txt;`.
- Outputs: `bookB4.out` (16 statements, all TRUE), `bookB5.out` (25, all TRUE), `bookB6.out` (36, all TRUE).

## Numerical checks (Python 3 with python-flint; `lib.py` holds the shared determinant code)
| program | what | range | log |
|---|---|---|---|
| check_theorem_b.py | Theorem 1.1, determinants mod 2^61-1 and 2^31-1 | b=3..8, k<=120, n<=150 | check_theorem_b.log |
| check_zeros_b.py | Theorem 4.6 (zero sets of D, G, T), exact | b=4..7, t,k<30, n<70 | check_zeros_b.log |
| check_theta_sigma_b.py | theta>0 when T!=0; sigma in [0,1], sigma<1 => sigma<=b/(b+1) | b=4..7, k<40, n<50 | check_theta_sigma_b.log |
| check_levels_b.py | Proposition 5.6, all residues, common factor ±c^e in h and T | b=3..7, j<=5, q<10 | check_levels_b.log |
| check_closed_form_b.py | Lemmas 6.1, 6.2 (pair identities, closed form), exact | b=3,4,5,7, m,q<14 | check_closed_form_b.log |
| check_identities_base_b.py | Lemma 4.4 (border identities), exact with signs | b=3,4,5,7 | check_identities_base_b.log |
| check_book_b.py | Lemma 7.1 by brute force | b=3..8, n,k<300 | check_book_b.log |

Usage: `python <program> <b> <ranges...>` as in the first lines of each program.

## referee_checks/
Exact-arithmetic scripts (python-flint) written by the three independent AI read-throughs described in the paper's "Use of AI tools" section: A (Sections 2-4, bookkeeping, main proof), B (Section 5, reductions), C (Section 6, pair and positivity). All reported 0 failures.
