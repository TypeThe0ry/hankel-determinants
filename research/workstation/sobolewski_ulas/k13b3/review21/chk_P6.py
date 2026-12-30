import sys, time
sys.path.insert(0, '/data/projects/math/sobolewski_ulas/k13b3/review21')
from base import *

UMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20
c = C
bad = []
cnt = {}
def chk(name, cond, info=''):
    cnt[name] = cnt.get(name, 0) + 1
    if not cond:
        bad.append((name, info)); print('FAIL', name, info, flush=True)

def inDm(u, offs):
    return any(inD(u + o) for o in offs)

t0 = time.time()
minfrac = {}
for u in range(UMAX + 1):
    s, sp = (sig(1, u) if D(1, u) else None), (sig(1, u+1) if D(1, u+1) else None)
    t = sig(2, u) if D(2, u) else None
    tp = sig(2, u+1) if D(2, u+1) else None
    for rp in range(3):
        q = 3*u + rp
        Ph = Phi(6, 5, q)
        # linearity
        chk('P lin', P(6, 5, q, 2, 1) - P(6, 5, q, 2, 0) == Ph, q)
        chk('P lin mu1', P(6, 5, q, 1, 1) - P(6, 5, q, 1, 0) == Ph, q)
        if rp in (1, 2) and inDm(u, (0, 1, 2)):
            M = lambda uu: 1 + sig(1, uu) + 2*sig(2, uu)
            Mp = 1 + sp + 2*t
            # Delta', ell
            Dl = sig(5, q+1) - sig(5, q)
            ell = Fr(G(5, q), D(5, q+1))
            if rp == 1:
                chk('rho1 T(q+1)=0', T(6, q+1) == 0, q)
                chk('rho1 Phi', Ph == c * D(5, q+1) * T(6, q), q)
                chk('rho1 Delta\'', Dl == 1/Mp, q)
                chk('rho1 ell', ell == Fr(D(2, u), G(2, u)), q)
                chk('rho1 h/T', Fr(h(6, 3*u+2), T(6, 3*u+1)) == -Fr(G(2, u), D(2, u))**2, q)
                chk('rho1 gam/T', Fr(gam(6, 3*u+1), T(6, 3*u+1)) == -Fr(G(2, u), D(2, u)), q)
                chk('rho1 Dq/Dq1', Fr(D(5, q), D(5, q+1)) == ell**2 / Dl, q)
            else:
                chk('rho2 T(q)=0', T(6, q) == 0, q)
                chk('rho2 Phi', Ph == D(5, q) * T(6, q+1), q)
                chk('rho2 sig5q=1', sig(5, q) == 1, q)
                chk('rho2 Delta\'', Dl == -1/M(u+1), q)
                nu2 = Fr(G(2, u), D(2, u+1))
                chk('rho2 ell', ell == nu2 / M(u+1), q)
                chk('rho2 G/D', Fr(G(5, q), D(5, q)) == Dl / ell, q)
            chk('Phi!=0 rho12', Ph != 0, q)
            for mu in (1, 2):
                val = Fr(P(6, 5, q, mu, 0), Ph)
                if rp == 1:
                    pred = theta(2, u+1) + (t - sp)/2 + 3*mu - Fr(7, 2) - Fr(mu*mu, 2)
                else:
                    pred = theta(2, u+1) + (tp - sp)/2 + 3*mu - Fr(7, 2) - Fr(mu*mu, 2)
                chk('rho%d closed mu%d' % (rp, mu), val == pred, (q, val, pred))
                lb = theta(2, u+1) + (0 if mu == 2 else -Fr(3, 2))
                chk('rho%d bound mu%d' % (rp, mu), pred >= lb, q)
        if rp == 0 and u >= 1 and inDm(u, (0, 1)):
            M = 1 + s + 2*t; Mp = 1 + sp + 2*t
            dh = Fr(D(1, u+1), D(1, u)); gh = Fr(G(1, u), D(1, u)); nu = Fr(G(1, u), D(1, u+1))
            rh = Fr(T(2, u+1)) / (c * dh * T(2, u))
            Dh = sp - s; bh = theta(2, u) - theta(2, u+1)
            Wh = nu * Fr(gam(2, u), T(2, u))
            chk('Wh alt', Wh == gh * gam(2, u) / (dh * T(2, u)), u)
            chk('Dh=g^2/d', Dh == gh**2 / dh, u)
            chk('T6 nonzero', T(6, q) != 0 and T(6, q+1) != 0, q)
            chk('beta6', theta(6, q) - theta(6, q+1) == bh, q)
            Dl = sig(5, q+1) - sig(5, q)
            chk('rho0 Delta\'', Dl == Dh / (M * Mp), q)
            ell = Fr(G(5, q), D(5, q+1))
            chk('rho0 ell', ell == nu / Mp, q)
            rp_ = ell**2 * T(6, q+1) / (c * Dl * T(6, q))
            chk('rho0 r\'', rp_ == M * rh / Mp, q)
            Wp = ell * Fr(gam(6, q), T(6, q))
            chk('rho0 W\'', Wp == Wh / Mp, q)
            chk('Phi!=0 rho0', Ph != 0, q)
            for mu in (1, 2):
                val = Fr(P(6, 5, q, mu, 0), Ph)
                # generic formula from thirteen, with H6/W5
                gen = 2*mu - 3 - Fr(mu*mu, 2)*sig(5, q) + theta(6, q+1) + (bh - Fr(mu*mu, c)*Dl - Fr(2*mu, c)*Wp)/(rp_ + 1)
                chk('rho0 generic mu%d' % mu, val == gen, q)
                pred = theta(2, u) + 2*mu - 3 - Fr(mu*mu, 2)*(1 - 1/M) + Fr(3, 2)*t \
                    - (M*rh*bh + Fr(mu*mu, 2)/M*Dh + mu*Wh) / (M*rh + Mp)
                chk('rho0 closed mu%d' % mu, val == pred, (q, val, pred))
                # sign facts
                if u % 3 == 0 and u >= 3:
                    chk('u=3p signs', rh < Fr(-9, 2) and bh < 0 and Wh > 0 and Dh > 0, u)
                    chk('u=3p num>0, den<0', (M*rh*bh + Fr(mu*mu, 2)/M*Dh + mu*Wh) > 0 and M*rh + Mp < 0, u)
                if u % 3 == 1 and u >= 4:
                    p = (u - 1) // 3
                    ok = -1 < rh < 0 and bh > 0 and Wh < 0 and Dh < 0 and s == 1
                    ok = ok and (rh >= Fr(-1, 3) if p % 3 else (rh >= Fr(-2, 3) and sp >= Fr(2, 3)))
                    chk('u=3p+1 signs', ok, u)
                    chk('u=3p+1 num<0, den>0', (M*rh*bh + Fr(mu*mu, 2)/M*Dh + mu*Wh) < 0 and M*rh + Mp > 0, u)
                if u % 3 in (0, 1) and u >= 3:
                    chk('u=3p,3p+1 bound', val >= theta(2, u) + 2*mu - 3 - Fr(mu*mu, 2), u)
                if u % 3 == 2:
                    p = (u - 2) // 3
                    tau = 2*sig(0, p+1) + sig(1, p); taup = 2*sig(0, p+1) + sig(1, p+1); a = taup - tau
                    chk('q532 rh', rh == -(1+tau)/(1+taup), u)
                    chk('q532 Dh', Dh == a/((1+tau)*(1+taup)), u)
                    chk('q532 bh', bh == -a/2, u)
                    chk('q532 Wh', Wh == -a/(1+taup), u)
                    chk('q532 sp', sp == taup/(1+taup), u)
                    chk('q532 s', s == tau/(1+tau), u)
                    chk('t=1 at 3p+2', t == 1, u)
                    chk('den 3p+2', M*rh + Mp == 2*a*(1+t)/(1+taup), u)
                    if mu == 2:
                        cf = theta(2, u) + (6*t*t - 2*t*tau - 2*tau + 3) / (4*(1+t))
                    else:
                        cf = theta(2, u) + (3*t*t - t*tau - t - tau - 2) / (2*(1+t))
                    chk('3p+2 closed mu%d' % mu, val == cf, (u, val, cf))
                    chk('theta2 3p+2 >= theta_{p+1}+1/2', theta(2, u) >= theta(1, p+1) + Fr(1, 2), u)
                key = (u % 3, mu)
                minfrac[key] = min(minfrac.get(key, 99), float(val - theta(2, u)))
    print('u', u, len(bad), round(time.time()-t0, 1), flush=True)

print('min of (P/Phi - x-coefficient - theta2_u) at x=0, by (u mod 3, mu):', minfrac)
print('counts', cnt)
print('TOTAL FAILS', len(bad))
for b in bad[:50]: print(b)
