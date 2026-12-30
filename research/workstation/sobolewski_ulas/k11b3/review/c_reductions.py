"""Reduction formulas of Theorem eleventwelve (exact), up to sign and powers of 2.
k=11: det H11_{3p}   = D4_p D3_p (h4_p + lam T4_p),  lam = 1 + (s4_p - s3_p)/2
      det H11_{3q+2} = D4_q D3_{q+1} (h4_{q+1} + lam T4_{q+1}), lam = 1 + (s4_q - s3_{q+1})/2
      det H11_{3q+1} = D4_q P^(4,1)_q(2 + s4_q/2)
   also the exact (hypothesis-free) form of Lemma red8:
      det H11_n = (-c)^{n2} (D4_{n2} det M(2) + S4_{n2}/c E_M)
k=12: det H12_{3p+rho} = (D4_p)^2 (h4_{p+rho} + 3/2 s4_p T4_{p+rho}), rho=0,1
      det H12_{3p+2} = T4_{p+1} (G4_p)^2"""
import sys, time
from fractions import Fraction as Fr
from common import *

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 150
t0 = time.time()
errs, checked = [], {}


def chk(tag, n, lhs, rhs):
    if lhs == 0 and rhs == 0:
        checked[tag] = checked.get(tag, 0) + 1
        return
    if pow2_ratio(lhs, rhs) is None:
        errs.append((tag, n, lhs, rhs))
    else:
        checked[tag] = checked.get(tag, 0) + 1


for n in range(1, NMAX + 1):
    d11 = h(11, n)
    d12 = h(12, n)
    q, rho = divmod(n, 3)
    if rho == 0:
        p = q
        # polynomial (hypothesis-free) version: D4 D3 h4 + D4 (D3 - S3/2) T4 ... use exact red8 form
        if D(4, p) and D(3, p):
            lam = 1 + (sig(4, p) - sig(3, p)) / 2
            chk('k11 3p', n, d11, D(4, p) * D(3, p) * (h(4, p) + lam * T(4, p)))
        # hypothesis-free: (-c)^p (D4_p * detM(2) + S4_p/c * E_M), detM(x)=D3_p h4_p + (x-1)D3 T4 - S3/2 T4
        detM2 = D(3, p) * h(4, p) + (Fr(1) * D(3, p) - Fr(S(3, p), 2)) * T(4, p)
        EM = D(3, p) * T(4, p)
        chk('k11 3p polyform', n, d11, D(4, p) * detM2 + Fr(S(4, p), 2) * EM)
    elif rho == 2:
        if D(4, q) and D(3, q+1):
            lam = 1 + (sig(4, q) - sig(3, q+1)) / 2
            chk('k11 3q+2', n, d11, D(4, q) * D(3, q+1) * (h(4, q+1) + lam * T(4, q+1)))
        detM2 = D(3, q+1) * h(4, q+1) + (Fr(1) * D(3, q+1) - Fr(S(3, q+1), 2)) * T(4, q+1)
        EM = D(3, q+1) * T(4, q+1)
        chk('k11 3q+2 polyform', n, d11, D(4, q) * detM2 + Fr(S(4, q), 2) * EM)
    else:
        if D(4, q):
            x = 2 + sig(4, q) / 2
            chk('k11 3q+1', n, d11, D(4, q) * P_mu(3, 4, 1, q, x))
        chk('k11 3q+1 polyform', n, d11, D(4, q) * P_mu(3, 4, 1, q, 2) + Fr(S(4, q), 2) * Phi(3, 4, q))
    # k = 12
    p, rho = divmod(n, 3)
    if rho in (0, 1):
        m = p + rho
        chk('k12 3p+rho', n, d12, D(4, p)**2 * h(4, m) + Fr(3, 2) * D(4, p) * S(4, p) * T(4, m))
    else:
        chk('k12 3p+2', n, d12, T(4, p+1) * G(4, p)**2)
print(f"n=1..{NMAX}: checked {checked}")
print("errors:", errs[:20], len(errs))
print(f"time {time.time()-t0:.1f}s")
