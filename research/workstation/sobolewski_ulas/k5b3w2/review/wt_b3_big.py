"""Prop Wt, b=3, t=2, from the referee's own cached exact sequences (local pickle written by b3_ref.py; trusted)."""
import pickle, sys
from common import inD
from fractions import Fraction as Fr
N = int(sys.argv[1])
Z = pickle.load(open('seq_b3_%d.pkl' % N, 'rb'))
D, S, G = Z['D']['W0'], Z['S']['W0'], Z['G']['W0']
D1, S1, G1 = Z['D']['W1'], Z['S']['W1'], Z['G']['W1']
D2, S2 = Z['D']['W2'], Z['S']['W2']
bad = 0
for n in range(N - 2):
    q, rho = divmod(n, 3)
    # b=3, t=2: rho=0 and rho=b-t=1 are the 'zero pairs' cases, rho=2=b-t+1=b-1 the 'one pair' case
    if rho == 0:
        A = D1[q] * (D[q] * D1[q]); B = D1[q] * (S[q] * D1[q] + 2 * D[q] * S1[q])
    elif rho == 1:
        A = D1[q] * (D[q + 1] * D1[q]); B = D1[q] * (S[q + 1] * D1[q] + 2 * D[q + 1] * S1[q])
    else:
        A = 0; B = D[q + 1] * G1[q] ** 2
    ok = (D2[n] - S2[n], S2[n]) in ((A, B), (-A, -B))
    win = any(inD(m, 3) for m in range(n - 1, n + 3))
    ok = ok and (win == (D2[n] != 0)) and (D2[n] != 0 or S2[n] == 0)
    if D2[n]: ok = ok and 0 <= Fr(S2[n], D2[n]) <= 1
    if not ok: bad += 1; print('FAIL', n)
print('Wt b=3 t=2 n<%d bad=%d' % (N - 2, bad))
