"""Exact (fmpz) checks of Lemma border, Cor borderc, Lemma Wall, Lemma Gall, Thm zeros.
usage: exact_checks.py TMAX NMAX"""
import sys, json
from fractions import Fraction as F
from common import Wq, Hq, pred, C

TMAX, NMAX = int(sys.argv[1]), int(sys.argv[2])
c = C
# need t up to TMAX+1 (Phi uses m-1 and m), n up to NMAX+1
D, S, G, h, T, gam = {}, {}, {}, {}, {}, {}
for t in range(TMAX + 2):
    for n in range(NMAX + 2):
        D[t, n], S[t, n], G[t, n] = Wq(t, n)
for k in range(1, TMAX + 2):
    for n in range(NMAX + 2):
        h[k, n], T[k, n], gam[k, n] = Hq(k, n)
fails = []
def chk(cond, msg):
    if not cond:
        fails.append(msg)
cnt = {}
def inc(key):
    cnt[key] = cnt.get(key, 0) + 1
# base conventions
for t in range(TMAX + 2):
    chk(D[t, 0] == 1 and S[t, 0] == 0 and G[t, 0] == 1, f"base t={t}")
# Lemma border
for k in range(1, TMAX + 2):
    for n in range(1, NMAX + 2):
        chk(T[k, n] == c ** (n - 1) * G[k, n - 1], f"T border k={k} n={n}"); inc('Tborder')
        chk(gam[k, n] == c ** (n - 1) * (c * D[k, n] - 3 * S[k, n]), f"gamma border k={k} n={n}"); inc('gborder')
for m in range(1, TMAX + 2):
    for q in range(0, NMAX + 1):
        Phi = D[m - 1, q] * T[m, q + 1] + c * D[m - 1, q + 1] * T[m, q]
        chk(Phi == c ** q * G[m - 1, q] * D[m, q], f"Phi m={m} q={q}"); inc('Phi')
        # (*) for q>=1
        if q >= 1:
            chk(D[m-1, q]*G[m, q] + D[m-1, q+1]*G[m, q-1] == G[m-1, q]*D[m, q], f"star m={m} q={q}")
        # corollary
        if Phi != 0 and q >= 1:
            Y = F(G[m - 1, q] * gam[m, q], Phi)
            chk(Y == 1 - F(3, c) * F(S[m, q], D[m, q]), f"Y m={m} q={q}"); inc('Y')
            X1 = F(D[m-1, q]*T[m, q+1], Phi); X2 = F(c*D[m-1, q+1]*T[m, q], Phi)
            chk(X1 == F(D[m-1, q]*G[m, q], G[m-1, q]*D[m, q]), f"X1 m={m} q={q}")
            chk(X2 == F(D[m-1, q+1]*G[m, q-1], G[m-1, q]*D[m, q]), f"X2 m={m} q={q}")
            if X2 != 0:
                chk(X1 / X2 == F(D[m-1, q]*G[m, q], D[m-1, q+1]*G[m, q-1]), f"r' m={m} q={q}"); inc('Xr')
        if q >= 1:
            chk((Phi == 0) == (G[m-1, q] == 0 or D[m, q] == 0), f"Phi zero m={m} q={q}")
for k in range(1, TMAX + 2):
    for n in range(1, NMAX + 2):
        z = (D[k, n] == 0) or (F(S[k, n], D[k, n]) == F(c, 3))
        chk((gam[k, n] == 0) == z, f"gamma zero k={k} n={n}"); inc('gzero')
        if gam[k, n] == 0 and D[k, n] != 0:
            inc('gamma0_with_sigma_2/3')
# Lemma Wall: D=0 => S=0 ; sigma in [0,1]; table
signs = {}
for t in range(TMAX + 1):
    s, tau = divmod(t, 3)
    for n in range(1, NMAX + 1):
        q, rho = divmod(n, 3)
        if D[t, n] == 0:
            chk(S[t, n] == 0, f"D=0 but S!=0 t={t} n={n}"); inc('D0')
        else:
            sg = F(S[t, n], D[t, n]); chk(0 <= sg <= 1, f"sigma range t={t} n={n}")
        a0 = (s, q); a1 = (s, q + 1); b0 = (s + 1, q)
        def kap(blocks, mult):
            # det N * kappa as polynomial: prod d + sum mult_i * S_i * prod_{others} ...
            # blocks: list of (key, power, weight) with det = D^power, 1^T N^{-1} 1 contribution weight*sigma
            pass
        tab = None
        if tau == 0:
            if rho == 0:
                d = D[a0]; tab = d**3 + 3*d*d*S[a0]; gsq = False
            elif rho == 1:
                tab = G[a0]**2 * D[a0]; gsq = True
            else:
                tab = G[a0]**2 * D[a1]; gsq = True
        elif tau == 1:
            if rho == 0:
                A_, B_ = a0, b0
            elif rho == 2:
                A_, B_ = a1, b0
            if rho == 1:
                tab = G[a0]**2 * D[b0]; gsq = True
            else:
                a, b = D[A_], D[B_]
                tab = a*a*b + 2*a*b*S[A_] + a*a*S[B_]; gsq = False
        else:
            if rho == 2:
                tab = G[b0]**2 * D[a1]; gsq = True
            else:
                A_ = a0 if rho == 0 else a1; B_ = b0
                a, b = D[A_], D[B_]
                tab = a*b*b + S[A_]*b*b + 2*a*b*S[B_]; gsq = False
        chk(D[t, n] == tab or D[t, n] == -tab, f"Wall table t={t} n={n}"); inc('Wall')
        if tab != 0:
            signs.setdefault((tau, rho), set()).add((1 if D[t, n] == tab else -1, q % 2))
        if gsq:
            chk(S[t, n] == D[t, n], f"S=D (G^2 case) t={t} n={n}")
        # Gall table
        if tau == 0:
            g = [G[a0]*D[a0]**2, 0, G[a0]*D[a1]**2][rho]
            fac = [[D[a0]], [G[a0], D[a0]], [G[a0], D[a1]]][rho]
        elif tau == 1:
            g = [G[a0]*D[a0]*D[b0], G[a0]*D[a1]*D[b0], G[b0]*D[a1]**2][rho]
            fac = [[D[a0], D[b0]], [G[a0], D[b0]], [D[a1], D[b0]]][rho]
        else:
            g = [G[a0]*D[b0]**2, G[b0]*D[b0]*D[a1], G[b0]*D[(s+1, q+1)]*D[a1]][rho]
            fac = [[D[a0], D[b0]], [D[a1], D[b0]], [G[b0], D[a1]]][rho]
        chk(G[t, n] == g or G[t, n] == -g, f"Gall table t={t} n={n}"); inc('Gall')
        chk((D[t, n] == 0) == any(x == 0 for x in fac), f"Gall D-zero t={t} n={n}")
        # Theorem zeros
        chk((D[t, n] == 0) == pred('D', n, t), f"thm D t={t} n={n}"); inc('thmD')
        chk((G[t, n] == 0) == pred('G', n, t), f"thm G t={t} n={n}"); inc('thmG')
for k in range(1, TMAX + 1):
    for n in range(1, NMAX + 1):
        chk((T[k, n] == 0) == pred('T', n, k), f"thm T k={k} n={n}"); inc('thmT')
print(json.dumps({'TMAX': TMAX, 'NMAX': NMAX, 'fails': fails[:50], 'nfails': len(fails), 'counts': cnt,
                  'wall_signs': {str(k): sorted(v) for k, v in signs.items()}}))
