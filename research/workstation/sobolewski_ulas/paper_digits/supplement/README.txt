Supplement to "Hankel determinants of digit-counting sequences: a last-digit reduction and zero sets in every base" (Y. Fu).

All proofs are given in full in the paper. The programs below compute the polynomials used in Proposition 4.1 and Section 5 and run independent checks; each has its log (.log) next to it.

Requirements: Python 3.12, python-flint 0.9.0, SymPy 1.14.0.

identities.py b a          polynomials A,B,C,E of Theorem 1.2 for base b, digit a (logs id_b_a.log, b<=5)
check_identities.py        compares them with actual determinants of D_{bq+rho} and Z, q<16
check_compression_lemma.py Lemma 2.2 on random integer matrices
check_H_step.py b a        Proposition 3.2 for n<60
recursion_general.py b a N theta_n through the recursions, exact rationals, every divisor checked
check_41_recursion.py      the same for (4,1), N = 10^6
zero_sets.py b N           zero sets of det H_n modulo two primes (table of Section 11)
zero_sets_700.py N         zero sets for (4,1), (5,1), (5,2), n <= 700
check_51_gq.py             exact delta_q, tau_q for (5,1), q < 180; q with g_q = 0
check_51_n567.py           exact det H_566 and det H_567 for (5,1)
check_51_2827.py           det H_n modulo two primes for (5,1), 2826 <= n <= 2836
check_large_zero_sets.py   Theorem 6.1 descriptions vs recursions (n<=200000) and direct determinants (n<=700)
zero_sets_blocks.py        zero sets for block-counting sequences (Section 11, "Longer blocks")
poly_runs.log              exit codes of the identities.py runs
check_digit_bminus1.py 9 100000 400   Section 7 (digit b-1, all b): table of Prop 7.4 vs block determinants,
                           sets of Lemma 7.5, Theorem 7.1 vs recursions (n<=1e5) and det H_n mod two primes (n<=400);
                           log check_digit_bminus1.log
check_digit_bminus2.py 10 60000 400   Section 8 (digit b-2, all b>=5): table of Prop 8.3 (closed forms in
                           forms_bminus2.py) vs block determinants, sets of Lemma 8.5, Theorem 8.1 vs recursions
                           (n<=60000) and det H_n mod two primes (n<=400), sampled inequalities of Lemma 8.4;
                           log check_digit_bminus2.log
forms_bminus2.py           the polynomials and the table of Proposition 8.3, used by check_digit_bminus2.py
check_digit_bminus3.py b N Section 11 (digit b-3): coefficients from Lemma 7.2 by exact interpolation, recursions,
                           comparison with Conjecture 11.1 for b=6,7,8 (n<=400000) and 9<=b<=12 (n<=3b^4);
                           log check_digit_bminus3.log
check_every_digit.py B N   Section 9 (Theorem 9.1, zeros for every digit): minors mu_k, mu_k' vanish for k in I(b,a), b<=B;
                           predicted zeros have det H_n = 0 mod 10^9+7 for n<=N;
                           second statement (digits a*+1, b-2-a*): boundary minors and the implication for n<=130. Run: python3 check_every_digit.py 12 160
                           log check_every_digit.log
modp_and_signs.py          Section 11: signs of theta_n for eight pairs (n<=2e4), and the mod-19 automaton for (8,5)
                           (1543 reachable states; zeros mod 19 outside Conjecture 11.1). log modp_and_signs.log
check_dens41.py            Section 10 (density zero for (4,1)): Lemma orbit41 invariants on x_q, q<=3e5, and the window identity
                           of Lemma window41 on 300 random pairs. Run: python3 check_dens41.py 300000 ; log check_dens41.log
