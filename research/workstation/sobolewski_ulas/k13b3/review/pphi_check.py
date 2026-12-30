# Check the reduction formulas for k=13,14,15 (up to sign and powers of 2),
# and the P^(5,mu)/Phi^(5) formulas of the proof of Theorem thirteen.
import sys
from flint import fmpq, fmpz
from base import H, W, inD, c

UMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 8
H5, H2, H13, H14, H15 = H(5), H(2), H(13), H(14), H(15)
W0, W1, W2, W4, W5 = W(0), W(1), W(2), W(4), W(5)
errs = []; notes = []
def chk(cnd, m):
    if not cnd: errs.append(m); print("FAIL", m, flush=True)
def F(x, y=1): return fmpq(x, y)
def sig(Fm, n): return F(Fm.t(n)) / Fm.d(n)
def th(Fm, n): return F(Fm.d(n)) / Fm.t(n)
def inDD(u, sh): return any(inD(u - s) for s in sh)

def is_pow2_pm(r):
    r = F(r)
    if r == 0: return False
    if r < 0: r = -r
    p, q = int(r.p), int(r.q)
    return (p & (p - 1)) == 0 and (q & (q - 1)) == 0

def P5(mu, q, x):
    x = F(x); D4, S4, G4 = W4.d, W4.t, W4.g
    return (D4(q) * H5.d(q+1) + c * D4(q+1) * H5.d(q)
            + ((x + 2*mu - 3) * D4(q) - F(mu*mu) / c * S4(q)) * H5.t(q+1)
            + c * ((x + 2*mu - 3) * D4(q+1) - F(mu*mu) / c * S4(q+1)) * H5.t(q)
            - 2 * mu * G4(q) * H5.g(q))
def Phi5(q): return W4.d(q) * H5.t(q+1) + c * W4.d(q+1) * H5.t(q)

# ---- reduction formulas -------------------------------------------------
QMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 3 * UMAX + 2
for q in range(0, QMAX + 1):
    D4, S4 = W4.d, W4.t
    # k=13
    if q >= 1 and D4(q) != 0:
        lam = 2 - F(3, 2) * sig(W4, q)
        chk(is_pow2_pm(H13.d(3*q) / (D4(q)**2 * (H5.d(q) + lam * H5.t(q)))) or (H13.d(3*q) == 0 and H5.d(q) + lam * H5.t(q) == 0), ("r13_0", q))
    if D4(q) != 0:
        val = D4(q) * P5(2, q, 1 + sig(W4, q) / 2)
        chk((H13.d(3*q+1) == 0 and val == 0) or (val != 0 and is_pow2_pm(H13.d(3*q+1) / val)), ("r13_1", q))
    if D4(q+1) != 0:
        val = D4(q+1) * P5(2, q, 1 + sig(W4, q+1) / 2)
        chk((H13.d(3*q+2) == 0 and val == 0) or (val != 0 and is_pow2_pm(H13.d(3*q+2) / val)), ("r13_2", q))
    # k=14
    if q >= 1 and W5.d(q) * D4(q) != 0:
        lam = 1 + (sig(W5, q) - sig(W4, q)) / 2
        val = W5.d(q) * D4(q) * (H5.d(q) + lam * H5.t(q))
        chk((H14.d(3*q) == 0 and val == 0) or (val != 0 and is_pow2_pm(H14.d(3*q) / val)), ("r14_0", q))
    if W5.d(q) * D4(q+1) != 0:
        lam = 1 + (sig(W5, q) - sig(W4, q+1)) / 2
        val = W5.d(q) * D4(q+1) * (H5.d(q+1) + lam * H5.t(q+1))
        chk((H14.d(3*q+2) == 0 and val == 0) or (val != 0 and is_pow2_pm(H14.d(3*q+2) / val)), ("r14_2", q))
    if W5.d(q) != 0:
        val = W5.d(q) * P5(1, q, 2 + sig(W5, q) / 2)
        chk((H14.d(3*q+1) == 0 and val == 0) or (val != 0 and is_pow2_pm(H14.d(3*q+1) / val)), ("r14_1", q))
    # k=15 (polynomial form, valid without D5 != 0)
    for rho in (0, 1):
        if 3*q + rho == 0: continue
        m = q + rho
        val = W5.d(q)**2 * H5.d(m) + F(3, 2) * W5.d(q) * W5.t(q) * H5.t(m)
        chk((H15.d(3*q+rho) == 0 and val == 0) or (val != 0 and is_pow2_pm(H15.d(3*q+rho) / val)), ("r15", rho, q))
    val = H5.t(q+1) * W5.g(q)**2
    chk((H15.d(3*q+2) == 0 and val == 0) or (val != 0 and is_pow2_pm(H15.d(3*q+2) / val)), ("r15_2", q))
    print("reduction q", q, flush=True)

# ---- P/Phi formulas -----------------------------------------------------
D1, S1, G1 = W1.d, W1.t, W1.g
for u in range(0, UMAX + 1):
    ok2 = inDD(u, (0, -1, -2)); ok01 = inDD(u, (0, -1)) and u >= 1
    if not ok2: continue
    s = sig(W1, u) if W1.d(u) != 0 else F(0); sp = sig(W1, u+1); t = sig(W2, u); tp = sig(W2, u+1)
    L = 1 + 2*s + t; Lp = 1 + 2*sp + t; L1 = 1 + 2*sp + tp
    hth1 = th(H2, u+1)
    for rp in (0, 1, 2):
        q = 3*u + rp
        if rp < 2 and not ok01: continue
        if not (W4.d(q) != 0 and H5.t(q) != 0):
            chk(False, ("nonzero-needed", u, rp)); continue
        D4q = W4.d(q); D4q1 = W4.d(q+1)
        s4 = sig(W4, q)
        Dp = (sig(W4, q+1) if D4q1 != 0 else None)
        ell = F(W4.g(q)) / D4q1 if D4q1 != 0 else None
        th5q = th(H5, q); th5q1 = th(H5, q+1) if H5.t(q+1) != 0 else None
        Dl = Dp - s4
        beta = th5q - th5q1
        r_ = ell**2 * H5.t(q+1) / (c * Dl * H5.t(q))
        W_ = ell * H5.g(q) / H5.t(q)
        for mu in (1, 2):
            for x in (F(1), F(5, 2), F(7, 3)):
                lhs = P5(mu, q, x) / Phi5(q)
                gen = x + 2*mu - 3 - F(mu*mu, 2) * s4 + th5q1 + (beta - F(mu*mu, c) * Dl - F(2*mu, c) * W_) / (r_ + 1)
                chk(lhs == gen, ("general", u, rp, mu))
                if rp == 2:
                    val = x + 3*mu - F(5, 2) - F(mu*mu, 2) + hth1 - F(3, 2) * sp
                    chk(lhs == val, ("rho2", u, mu, lhs, val))
        chk(Phi5(q) == c * (Dl / ell**2) * D4q * H5.t(q) * (r_ + 1), ("Phi5", u, rp))
        chk(ell == F(W4.g(q)) / W4.d(q+1), ("ell", u, rp))
        if rp == 2:
            chk(s4 == 1 - 1 / Lp, ("2s4", u)); chk(th5q1 == hth1 + 1 + (tp - sp) / 2, ("2th", u))
            chk(beta == -(tp - t) / 2, ("2beta", u)); chk(Dl == (tp - t) / (Lp * L1), ("2Dl", u))
            chk(r_ == -Lp / L1, ("2r", u)); chk(W_ == -(tp - t) / L1, ("2W", u))
            chk(ell == (F(W2.g(u)) / W2.d(u+1)) / L1, ("2ell", u))
            continue
        # hat quantities
        hd = F(D1(u+1)) / D1(u); hr = F(H2.t(u+1)) / (c * hd * H2.t(u)); hDl = sp - s
        hb = th(H2, u) - th(H2, u+1); nu = F(G1(u)) / D1(u+1); hg = F(G1(u)) / D1(u)
        hW = nu * H2.g(u) / H2.t(u)
        chk(hg**2 == hd * hDl and nu * hd == hg, ("hatid", u))
        Phat1 = lambda xx: xx - 1 - s / 2 + hth1 + (hb - hDl / 2 - hW) / (hr + 1)
        if rp == 1:
            chk(ell == nu / Lp, ("1ell", u))
            chk(s4 == 1, ("1s4", u)); chk(th5q1 == hth1 + 1 + (t - sp) / 2, ("1th", u))
            chk(Dl == -1 / Lp, ("1Dl", u)); chk(beta == (hb + hDl * hr / 2 - hW) / (hr + 1), ("1beta", u))
            chk(r_ == -hDl * hr / (Lp * (hr + 1)), ("1r", u)); chk(W_ == (hW - hDl * hr) / (Lp * (hr + 1)), ("1W", u))
            chk(F(H5.t(q+1)) / H5.t(q) == c * hd * hr / (hr + 1), ("1Tratio", u))
            chk(F(H5.g(q)) / H5.t(q) == hd * (hW - hDl * hr) / (hg * (hr + 1)), ("1gratio", u))
            for mu in (1, 2):
                for x in (F(1), F(5, 2)):
                    lhs = P5(mu, q, x) / Phi5(q)
                    val = (x + 2*mu - 2 - F(mu*mu, 2) + hth1 + (t - sp) / 2
                           + (Lp * hb + (Lp / 2 + mu) * hDl * hr - (Lp + mu) * hW + F(mu*mu, 2) * (hr + 1)) / (Lp * (hr + 1) - hDl * hr))
                    chk(lhs == val, ("rho1", u, mu))
        if rp == 0:
            chk(ell == 1 / hg, ("0ell", u))
            chk(s4 == 1 - 1 / L, ("0s4", u))
            chk(th5q1 == 1 + (t - s) / 2 + hth1 + (hb - hDl / 2 - hW) / (hr + 1), ("0th", u))
            chk(th5q1 == Phat1(2 + t / 2), ("0thPhat", u))
            chk(Dl == 1 / L, ("0Dl", u)); chk(beta == (hb * hr + hDl / 2 + hW) / (hr + 1), ("0beta", u))
            chk(r_ == L * (hr + 1) / hDl, ("0r", u)); chk(W_ == hW / hDl + 1, ("0W", u))
            N2 = (-(3*s + 5) * hDl - (4*s + 2*t + 6) * hW - 2 * (2*s + t + 1) * hb * hr
                  + (hr + 1) * (4 + t + t*t - s - 2*s*s + s*t))
            N1 = (-(3*s + 4) * hDl - (4*s + 2*t + 4) * hW - 2 * (2*s + t + 1) * hb * hr
                  + (hr + 1) * (t*t + s*t - 3*s - 2*s*s))
            for mu, Nm in ((1, N1), (2, N2)):
                for x in (F(1), F(5, 2)):
                    lhs = P5(mu, q, x) / Phi5(q)
                    chk(lhs == x + th(H2, u) + Nm / (2 * (hDl + L * (hr + 1))), ("rho0", u, mu))
        # sign facts / bounds
        p = u // 3
        if u % 3 == 0 and inD(p) and p >= 1:
            chk(hr < F(-9, 2) and hb < 0 and hW > 0 and 0 < hDl < F(3, 7) and sp == 1 and F(4, 7) < s <= F(3, 4)
                and hDl / abs(hr + 1) < F(6, 49), ("3p facts", u))
        if u % 3 == 1 and inD(p) and p >= 1:
            chk(-1 < hr < 0 and hb > 0 and hW < 0 and s == 1 and abs(hDl) <= hr + 1, ("3p+1 facts", u))
            chk(hr + 1 >= (F(2, 3) if p % 3 else F(1, 3)), ("3p+1 r", u, hr))
        if u % 3 == 2:
            sigp1 = sig(W0, p + 1)
            tau = 2 * sigp1 + sig(W1, p); taup = 2 * sigp1 + sig(W1, p + 1)
            taus = taup if rp == 1 else tau
            f2 = lambda T, tt: tt*tt*(1+T)**2 - tt*T**3 + tt*T**2 + 4*tt*T + 2*tt - 3*T**3 + 4*T**2 + 10*T + 4
            f1 = lambda T, tt: tt*tt*(1+T)**2 - tt*T**3 + 2*tt*T + tt - 3*T**3 - 4*T**2 - 3*T - 1
            vth = hth1 if rp == 1 else th(H2, u)
            for mu, fm in ((1, f1), (2, f2)):
                x = F(5, 2)
                lhs = P5(mu, q, x) / Phi5(q)
                val = x + vth + fm(taus, t) / (2 * (1 + taus) * (t * (1 + taus) + 3 * taus + 2))
                chk(lhs == val, ("3p+2 f", mu, u, rp, lhs, val))
            a = taup - tau
            if rp == 1:
                chk(Lp * (hr + 1) - hDl * hr == a * (Lp * (1 + taup) + 1) / (1 + taup)**2, ("den1", u))
            else:
                chk(hDl + L * (hr + 1) == a * (1 + L * (1 + tau)) / ((1 + tau) * (1 + taup)), ("den0", u))
        print("u", u, "rho'", rp, "ok", flush=True)
print("ERRORS:", errs)
