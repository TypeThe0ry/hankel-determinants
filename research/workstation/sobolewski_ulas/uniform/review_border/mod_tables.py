"""Check border identities, Phi identity, Wall/Gall tables (up to sign), S=D in G^2 cases,
D=0=>S=0, modulo P using modvals_t*.json (from mod_zero.py)."""
import json, glob
P = (1 << 61) - 1
V = {}
for f in glob.glob('modvals_t*.json'):
    o = json.load(open(f)); V[o['t']] = o
TM = max(V); NM = len(V[0]['D']) - 2
D = lambda t, n: V[t]['D'][n]
S = lambda t, n: V[t]['S'][n]
G = lambda t, n: V[t]['G'][n]
c = 2
bad = []; cnt = {}
def eq_pm(x, y):
    return (x - y) % P == 0 or (x + y) % P == 0
def inc(k): cnt[k] = cnt.get(k, 0) + 1
for k in range(1, TM + 1):
    for n in range(1, NM + 1):
        if (V[k]['T'][n] - pow(c, n - 1, P) * G(k, n - 1)) % P: bad.append(('T', k, n))
        if (V[k]['gam'][n] - pow(c, n - 1, P) * (c * D(k, n) - 3 * S(k, n))) % P: bad.append(('gam', k, n))
        inc('border')
for m in range(1, TM + 1):
    for q in range(0, NM):
        Phi = D(m-1, q) * V[m]['T'][q+1] + c * D(m-1, q+1) * V[m]['T'][q]
        if (Phi - pow(c, q, P) * G(m-1, q) * D(m, q)) % P: bad.append(('Phi', m, q))
        inc('Phi')
for t in range(TM + 1):
    s, tau = divmod(t, 3)
    if s + 1 > TM: continue
    for n in range(1, NM + 1):
        q, rho = divmod(n, 3)
        a0 = (s, q); a1 = (s, q+1); b0 = (s+1, q)
        if D(t, n) == 0 and S(t, n) != 0: bad.append(('DS', t, n))
        if tau == 0:
            tab = [D(*a0)**3 + 3*D(*a0)**2*S(*a0), G(*a0)**2*D(*a0), G(*a0)**2*D(*a1)][rho]; gsq = rho > 0
            g = [G(*a0)*D(*a0)**2, 0, G(*a0)*D(*a1)**2][rho]
        elif tau == 1:
            if rho == 1:
                tab = G(*a0)**2*D(*b0); gsq = True
            else:
                A = a0 if rho == 0 else a1; a, b = D(*A), D(*b0)
                tab = a*a*b + 2*a*b*S(*A) + a*a*S(*b0); gsq = False
            g = [G(*a0)*D(*a0)*D(*b0), G(*a0)*D(*a1)*D(*b0), G(*b0)*D(*a1)**2][rho]
        else:
            if rho == 2:
                tab = G(*b0)**2*D(*a1); gsq = True
            else:
                A = a0 if rho == 0 else a1; a, b = D(*A), D(*b0)
                tab = a*b*b + S(*A)*b*b + 2*a*b*S(*b0); gsq = False
            g = [G(*a0)*D(*b0)**2, G(*b0)*D(*b0)*D(*a1), G(*b0)*D(s+1, q+1)*D(*a1)][rho]
        if not eq_pm(D(t, n), tab): bad.append(('Wall', t, n))
        if gsq and (S(t, n) - D(t, n)) % P: bad.append(('S=D', t, n))
        if not eq_pm(G(t, n), g): bad.append(('Gall', t, n))
        inc('tables')
print(json.dumps({'TMAX': TM, 'NMAX': NM, 'bad': bad[:20], 'nbad': len(bad), 'counts': cnt}))
