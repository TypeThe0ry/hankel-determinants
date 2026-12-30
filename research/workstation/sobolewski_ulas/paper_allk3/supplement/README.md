# Supplement to "The singular Hankel matrices of the shifted ternary sum of digits"

Nothing here is needed for the proofs; every statement of the paper is proved in the text.

## walnut/ — machine proofs (Walnut 8.0-alpha, commit in WALNUT_COMMIT)
Run from the Walnut directory (`./build.sh`, then `./walnut.sh`) after copying the `.txt` files to `Command Files/`,
then `load t2.txt;` etc. Outputs of our run are the `.out` files.
- `book.txt`: predicates. `gd(x,p)`: p is a power of 3 and the base-3 digit of x at p is 1 (x in I^G_l, p=3^{l-1}).
  `idd`, `itt`, `ihh`: membership in I^D, I^T, I^H. `gg`, `dd`, `tt`, `hh`: both arguments in the same level.
- `t2.txt`: Lemma 7.1 (bookkeeping), rows c00..c22 (j>=1 in the rows with tau=0). All TRUE.
- `t6.txt`: rows (0,0), (0,1), (0,2) with j=0 (z00..z02). All TRUE.
- `t3.txt`: control. Dropping the last disjunct of P in row (1,1) gives FALSE; a strengthened row (0,2) is TRUE.
- `t5.txt`: the digit recursions in the proof of Theorem 4.5 (zero sets) and TT(n,n+k) <=> GG(n-1,n-1+k). All TRUE.
- `t1.txt`, `t4.txt`: sanity checks of the encodings (t4 prints the predicates for a,b<=40).

## checks/ — numerical sanity checks (Python 3 + python-flint; logs alongside)
- `check_theorem.py 150 200`: Theorem 1.1 vs determinants mod 2^61-1 and 2^31-1, 0<=k<=150, n<=200 (30199 pairs, 0 bad).
- `check_zeros.py 40 110`: Theorem 4.5, exact (4469 cases, 0 bad).
- `check_level3j.py`: Proposition 5.3(a) with exact sign/power, j<=4; theta^{(0)}_n>0 for 2<=n<60.
- `check_levels_all.py`: Proposition 5.3(b),(c) at all residues, exact powers, same sign in h and T, j<=5, q<12.
- `check_closed_form.py 30 30`: Lemma 6.2 (closed form), exact rationals.
- `check_scheme.py 400`: the induction of Section 7 on zero patterns, k<400, n<1200 (0 bad).
- `check_identities_base_b.py b K N`: all three identities of Lemma 4.3 with 3 -> b, exactly with signs, 0<=k<30 (b=3,4,5,7).
