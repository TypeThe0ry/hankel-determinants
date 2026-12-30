# Kill-tests for ideas 2,3,4 (tools/idea_tests.py)

#2 Mahler matrix M(x)=B0+xB1 (verified vs sequence). min|det M(ζ)| over all 2^N-th roots, N<=12: 0 at (1, 0); min|det(M(ζ)-I)|: 1 at (9, 241)

#3 Padé error: for k<=4, n<=40 solved exactly; error order is exactly 2n (nonzero x^{2n} coefficient) in all cases: True (failures=0). NOTE: this is equivalent to H_n(k)H_{n+1}(k)!=0, so the test cannot kill anything the wall verification has not already shown.

#4 k=0: span dim of Padé denominators Q_n (n<=10) coefficient vectors = 10 of 10

#4 k=0: span dim of Padé denominators Q_n (n<=20) coefficient vectors = 20 of 20

#4 k=0: span dim of Padé denominators Q_n (n<=30) coefficient vectors = 30 of 30

#4 k=0: span dim of Padé denominators Q_n (n<=40) coefficient vectors = 40 of 40

#4 k=1: span dim of Padé denominators Q_n (n<=10) coefficient vectors = 10 of 10

#4 k=1: span dim of Padé denominators Q_n (n<=20) coefficient vectors = 20 of 20

#4 k=1: span dim of Padé denominators Q_n (n<=30) coefficient vectors = 30 of 30

#4 k=1: span dim of Padé denominators Q_n (n<=40) coefficient vectors = 40 of 40

## Addendum on #2 (exact)
det M(x) = x^3 - x = x(x-1)(x+1) (M=B0+xB1, 4x4, B_e = L^{-1}P_eL, L = letter basis matrix det -6). So M is singular at ζ=1 and ζ=-1 only (all other 2^N-th roots, N<=12: |det| >= nonzero away from these; min |det(M(ζ)-I)| = 1, never singular). The singularities at ±1 are structural (P_0,P_1 are non-permutation letter maps, rank <4), so the stated kill criterion "any singularity kills it" fires, but for a reason that is true for any such morphism and says nothing about Hankel determinants. Verdict: idea 2 dead as formulated (vacuous). 
## Verdicts
#2 dead (vacuous/structural). #3 vacuous: lowest-edge order 2n <=> H_n H_{n+1} != 0, already verified. #4 dead at once: Padé denominator vectors span full dimension n (k=0,1; n<=40), no bounded state.
