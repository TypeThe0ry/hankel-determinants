Supplement to "The roots of Hankel determinants of weighted binary digit sums are units away from 2".
Python 3.12.16, python-flint 0.9.0, SymPy 1.14.0 (not needed for the logged runs).

runcheck.py  -> runcheck.log : Schubr's run formula H(n,t)=(-1)^n G~(n,t) U(n,t), exact, 2<=n<=40, five rational t.
direct.py 40 -> direct40.log : H(n,t) by exact integer determinants at integer points + interpolation, 2<=n<=40;
               factors: monic, constant term +-2^k with k<=deg, 2-adic Newton slopes in {0,1/2,1}; linear factors. Independent of the run formula.
survey.py 16 -> s16.log, writes facmap_16.pkl : numerators of U_c(t) for all primitive compositions c of length <=16, factored;
               cyclotomic factors and factors of t^l-2^l (l<=16) discarded.
newton.py facmap_16.pkl -> newton16.log : slopes, constant terms, and the number of factors shared by two primitive compositions (0).
cert.py facmap_9.pkl L 20000 L0 -> certificate search (Section 6), run for L0..L = 1..5, 6, 7 (concatenated output cert7.log) and 8 8 (cert8.log). facmap_9.pkl comes from survey.py 9.
cert3.py facmap_9.pkl L 200000 L0 -> invariant-disc certificate search (lem:disc, thm:cert), run for (L,L0) = (6,1), (7,7), (8,8), (9,9):
               outputs disc6.log, disc7.log, disc8.log, disc9.log ("ok c states" = certified; length = number of binary digits of n-1).
cert3_one.py facmap_9.pkl c CAP -> the same search for one composition c with state cap CAP;
               hard_211112.log (c=2,1,1,1,1,2), hard_111212.log (c=1,1,1,2,1,2), near2.log (c=1,6,1,1 and 7,1,1, CAP 200000; also reruns of 2 and 2,1,1,1,1,2); any CAP at least the logged number of states reproduces them.
cert3.py was last changed after the disc*.log runs: Arb max/min instead of Python max/min, and places with |t| within 1e-6 of 2 are skipped instead of declining the factor; this affects only factors with such a place (only (1,6,1,1) and (7,1,1)).
