# Run formula at t = 1 (exact rationals): (a) |H(2^k+1,1)| = max_{2<=n<=2^k+1} |H(n,1)| for k <= 12;
# (b) number of n in [n_k, 2^(k+1)] with |H(n,1)| >= |H(n+1,1)|, n_k = ceil(2^(k+2)/3), for k <= 10
#     (Conjecture 4.7(1) of Sobolewski-Ulas asserts that there are none).
from fractions import Fraction as F
from closed import H_closed
A = {n: abs(H_closed(n, F(1))) for n in range(2, 2**12 + 2)}
for k in range(1, 13):
    assert max(A[n] for n in range(2, 2**k + 2)) == A[2**k + 1], k
print('(a) maximum over n <= 2^k+1 attained at n = 2^k+1 for all k <= 12')
for k in range(1, 11):
    v = [n for n in range(-(-2**(k + 2) // 3), 2**(k + 1) + 1) if A[n] >= A[n + 1]]
    print('(b) k = %2d: %d violations' % (k, len(v)), ('first: %d' % v[0]) if v else '')
