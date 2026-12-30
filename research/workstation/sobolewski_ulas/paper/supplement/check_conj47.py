# Exact determinants H(n,1) for 22 <= n <= 33 (interval [n_4, 2^5+1]); counterexample to Conjecture 4.7(1).
from flint import fmpz_mat
from fractions import Fraction as F
from closed import H_closed
def s(n): return bin(n).count('1')
vals = {}
for n in range(2, 67):
    vals[n] = int(fmpz_mat(n, n, [s(i + j) for i in range(n) for j in range(n)]).det())
    assert vals[n] == H_closed(n, F(1))
for n in range(22, 34): print(n, vals[n])
assert abs(vals[25]) == 738 and abs(vals[26]) == 351
viol = [(k, n) for k in range(1, 5) for n in range(-(-2**(k + 2) // 3), 2**(k + 1) + 1) if abs(vals[n]) >= abs(vals[n + 1])]
print('violations of strict increase on [n_k, 2^(k+1)+1], k<=4:', viol)
