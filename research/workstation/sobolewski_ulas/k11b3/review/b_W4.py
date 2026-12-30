"""Lemma W4: formulas for D^(4), G^(4), sigma^(4) and zero sets (exact)."""
import sys, time
from fractions import Fraction as Fr
from common import D, S, G, sig, inD, meets

QMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 40
t0 = time.time()
errs = []


def eq_up_to_sign(a, b):
    return a == b or a == -b


for q in range(QMAX + 1):
    # D^(4)_{3q} = (D1_q)^2 D2_q L_q, polynomial form (D1)^2 D2 + 2 D1 S1 D2 + (D1)^2 S2
    f0 = D(1, q)**2 * D(2, q) + 2 * D(1, q) * S(1, q) * D(2, q) + D(1, q)**2 * S(2, q)
    if not eq_up_to_sign(D(4, 3*q), f0):
        errs.append(('D4_3q', q, D(4, 3*q), f0))
    f1 = G(1, q)**2 * D(2, q)
    if not eq_up_to_sign(D(4, 3*q+1), f1):
        errs.append(('D4_3q+1', q, D(4, 3*q+1), f1))
    f2 = (D(1, q+1)**2 * D(2, q) + 2 * D(1, q+1) * S(1, q+1) * D(2, q)
          + D(1, q+1)**2 * S(2, q))
    if not eq_up_to_sign(D(4, 3*q+2), f2):
        errs.append(('D4_3q+2', q, D(4, 3*q+2), f2))
    # rational forms with L, L' when defined
    if D(1, q) and D(2, q):
        L = 1 + 2*sig(1, q) + sig(2, q)
        if not eq_up_to_sign(Fr(D(4, 3*q)), D(1, q)**2 * D(2, q) * L):
            errs.append(('D4_3q L', q))
        if sig(4, 3*q) != 1 - 1/L:
            errs.append(('sig4_3q', q))
    if D(1, q+1) and D(2, q):
        Lp = 1 + 2*sig(1, q+1) + sig(2, q)
        if not eq_up_to_sign(Fr(D(4, 3*q+2)), D(1, q+1)**2 * D(2, q) * Lp):
            errs.append(('D4_3q+2 L', q))
        if sig(4, 3*q+2) != 1 - 1/Lp:
            errs.append(('sig4_3q+2', q))
    if D(4, 3*q+1) and sig(4, 3*q+1) != 1:
        errs.append(('sig4_3q+1', q))
    # G^(4)
    g = [G(1, q) * D(1, q) * D(2, q), D(1, q+1) * G(1, q) * D(2, q), D(1, q+1)**2 * G(2, q)]
    for rho in range(3):
        if not eq_up_to_sign(G(4, 3*q+rho), g[rho]):
            errs.append(('G4', q, rho, G(4, 3*q+rho), g[rho]))
        nz = G(4, 3*q+rho) != 0
        pr = inD(q) or inD(q+1) or (rho == 2 and inD(q+2))
        if nz != pr:
            errs.append(('G4 zero set', q, rho))

for n in range(3*QMAX + 3):
    d = D(4, n)
    if (d != 0) != meets(n-1, n+4):
        errs.append(('D4 zero set', n, d))
    if d == 0 and S(4, n) != 0:
        errs.append(('S4 nonzero with D4=0', n))
    if d != 0:
        s = sig(4, n)
        if not (0 <= s <= 1):
            errs.append(('sigma4 range', n, s))
print(f"q=0..{QMAX}, n<{3*QMAX+3}: errors {errs}")
print("sample D4:", [D(4, n) for n in range(12)])
print("sample G4:", [G(4, n) for n in range(12)])
print(f"time {time.time()-t0:.1f}s")
