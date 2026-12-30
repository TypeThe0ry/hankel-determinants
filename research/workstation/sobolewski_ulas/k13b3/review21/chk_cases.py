import sys, time
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
LIM = NMAX + 100
isD = bytearray(LIM + 50)
for m in range(LIM + 50):
    x = m; ok = 1
    while x:
        if x % 3 == 1: ok = 0; break
        x //= 3
    isD[m] = ok
def inD(m): return m >= 0 and isD[m] == 1
def meets(a, b): return any(inD(m) for m in range(a, b + 1))
def Gl(m, l):
    r = m % 3**l
    return 3**(l-1) + 2 <= r <= 3**l - 3**(l-1) - 1
def conj(n, k):
    L = 1
    while 3**(L-1) <= n + k + 3: L += 1
    return not any(Gl(n, l) and Gl(n + k, l) for l in range(1, L + 1))

bad = []; stat = {}
def chk(name, cond, info=''):
    if not cond:
        bad.append((name, info))
        if len(bad) < 30: print('FAIL', name, info, flush=True)
def st(key): stat[key] = stat.get(key, 0) + 1

t0 = time.time()
for k in (16, 17):
    for n in range(1, NMAX + 1):
        need = meets(n - 2, n + k)
        chk('reduction pred==conj', need == conj(n, k), (k, n))
        if not need: continue
        q, r = divmod(n, 3)
        if k == 16 and r == 0 or k == 17 and r in (0, 2):
            m = q if r == 0 else q + 1
            if k == 16:
                chk('k16 3q window', meets(q - 1, q + 5), n)
            elif r == 0:
                chk('k17 3p window', meets(q - 1, q + 5), n)
            else:
                chk('k17 3q+2 window', meets(q, q + 6), n)
            # D5/D6 factor nonzero via W5/W6 windows; h6 via sixseven window [m-2,m+6]
            if k == 16: chk('D5_q', meets(q - 1, q + 5), n)
            if k == 17 and r == 0: chk('D6,D5 at p', meets(q - 1, q + 6) and meets(q - 1, q + 5), n)
            if k == 17 and r == 2: chk('D6_q,D5_q+1', meets(q - 1, q + 6) and meets(q, q + 6), n)
            chk('h6 window', meets(m - 2, m + 6), n)
            continue
        # P orders: k16 r=1,2; k17 r=1
        if k == 16 and r == 1: chk('front D5_q', meets(q - 1, q + 5), n); front = 'D5_q'
        if k == 16 and r == 2: chk('front D5_q+1', meets(q, q + 6), n); front = 'D5_q+1'
        if k == 17 and r == 1: chk('front D6_q', meets(q - 1, q + 6), n); front = 'D6_q'
        u, rp = divmod(q, 3)
        inDD1 = inD(u) or inD(u + 1)
        tag = None
        if rp in (1, 2):
            if inDD1 or inD(u + 2): tag = 'rho%d:u in D,D-1,D-2' % rp
        else:
            if inDD1:
                if u <= 1: tag = 'rho0:u<=1 direct'
                elif u % 3 == 0: tag = 'rho0:u=3p'; chk('p in D, p>=1', inD(u // 3) and u >= 3, n)
                elif u % 3 == 1: tag = 'rho0:u=3p+1'; chk('p in D', inD(u // 3) and u >= 4, n)
                else: tag = 'rho0:u=3p+2'; p = u // 3; chk('p in D or D-1', inD(p) or inD(p + 1), n)
            elif inD(u - 1):
                tag = 'rho0:degenerate(1)'
                chk('deg1 conds', not inD(u + 2) and inD(3*u - 1) and meets(u - 1, u + 1), n)
                # factor in front must be D5_{3u} (k16 3q+1) or D6_{3u} (k17); deg1 formula uses D5_{3u}
                chk('deg1 front ok', front in ('D5_q', 'D6_q'), (k, n, front))
                if k == 17: chk('deg1 D6 nonzero', meets(u - 1, u + 2), n)
            elif inD(u + 2):
                tag = 'rho0:degenerate(2)'
                chk('deg2 conds', inD(3*u + 6) and not inD(u - 1), n)
                chk('deg2 front ok', front in ('D5_q+1', 'D6_q'), (k, n, front))
                if k == 17: chk('deg2 D6 nonzero', meets(u - 1, u + 2), n)
        chk('case covered', tag is not None, (k, n, q, u, rp))
        st((k, r, tag))
    print('k', k, 'done', len(bad), round(time.time() - t0, 1), flush=True)

# k=18 comparison
def pred18(n):
    p, r = divmod(n, 3)
    if r in (0, 1): return meets(p - 1, p + 6)
    q, vr = divmod(p, 3)
    return vr != 1 and (inD(q) or inD(q + 1) or inD(q + 2))
for n in range(1, NMAX + 1):
    chk('k18 pred==conj', pred18(n) == conj(n, 18), n)
# k=18 proof case (1): check the explicit residues claim
for n in range(1, NMAX + 1):
    p, r = divmod(n, 3)
    if r in (0, 1) and not meets(p - 1, p + 6):
        # find l' with p+1,p+6 in G_l' same quotient
        found = False
        for l in range(2, 15):
            if Gl(p + 1, l) and Gl(p + 6, l) and (p + 1) // 3**l == (p + 6) // 3**l:
                rr = p % 3**l
                ok = 3**(l-1) + 1 <= rr <= 3**l - 3**(l-1) - 7
                ok = ok and Gl(n, l + 1) and Gl(n + 18, l + 1)
                found = ok; break
        chk('k18 case1', found, n)
    if r == 2 and (p % 3) in (0, 2):
        q = p // 3
        if not (inD(q) or inD(q + 1) or inD(q + 2)):
            ok = False
            for l in range(2, 15):
                if 3**(l-1) <= q % 3**l <= 2 * 3**(l-1) - 3:
                    d = (q // 3**l) * 3**l + 3**(l-1) - 1; e = d + 3**(l-1) + 1
                    if inD(d) and inD(e) and not meets(d + 1, e - 1) and d < q and q + 2 < e:
                        ok = Gl(n, l + 2) and Gl(n + 18, l + 2); break
            chk('k18 case3', ok, n)
print('k18 done', len(bad), round(time.time() - t0, 1))
print('case statistics (k, n mod 3, tag): count')
for key in sorted(stat, key=str): print(key, stat[key])
print('TOTAL FAILS', len(bad))
