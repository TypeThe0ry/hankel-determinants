"""Lemma hat2(a): exact powers of c=2 (signs free). Uses referee's own local cache (trusted pickle)."""
import pickle
Z = pickle.load(open('seq_b3_245.pkl', 'rb'))
D, S, T = Z['D']['W0'], Z['S']['W0'], Z['S']['H1']
D1, TT = Z['D']['W1'], Z['S']['H2']
bad = 0
for p in range(0, 80):
    Phi = D[p] * T[p + 1] + 2 * D[p + 1] * T[p]
    for n, rhs in ((3*p, 2**(2*p) * D1[p] * D[p] * T[p]), (3*p+1, 2**(2*p) * D1[p] * Phi), (3*p+2, 2**(2*p+1) * D1[p] * D[p+1] * T[p+1])):
        if abs(TT[n]) != abs(rhs): bad += 1; print('FAIL', n)
print('hat2(a) exact powers, n<242, bad =', bad)
