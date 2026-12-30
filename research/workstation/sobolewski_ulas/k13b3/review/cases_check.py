# Pure combinatorics: case lists of the proof of Theorem thirteen, n up to NMAX.
import sys
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
M = NMAX + 40
isD = bytearray(M + 1)
for n in range(M + 1):
    m = n; ok = True
    while m:
        if m % 3 == 1: ok = False; break
        m //= 3
    isD[n] = ok
def inD(n): return 0 <= n <= M and isD[n]
def meets(a, b): return any(inD(e) for e in range(max(a, 0), b + 1))
def DD(u, sh): return any(inD(u + s) for s in sh)   # u in D - s for s in sh
bad = []
for k in (13, 14, 15):
    for n in range(1, NMAX + 1):
        if not meets(n - 2, n + k): continue
        q, rho = divmod(n, 3)
        if k == 15:
            p = q
            if rho < 2:
                if not meets(p - 1, p + 5): bad.append((k, n, "15a"))
            else:
                qq, vr = divmod(p, 3)
                cond = DD(qq, (0, 1)) if vr == 0 else DD(qq, (0, 1, 2))
                if not cond: bad.append((k, n, "15b"))
            continue
        hcase = (rho == 0) or (k == 14 and rho == 2)
        if hcase:
            # windows for D4/D5 factors and Theorem fivethree
            if k == 13:
                if not meets(q - 1, q + 4): bad.append((k, n, "h13"))
            elif rho == 0:
                if not (meets(q - 1, q + 4) and meets(q - 1, q + 5)): bad.append((k, n, "h14a"))
            else:
                if not (meets(q, q + 5) and meets(q - 1, q + 5)): bad.append((k, n, "h14b"))
            continue
        # P orders: k=13 rho=1,2 ; k=14 rho=1
        if k == 13 and rho == 1 and not meets(q - 1, q + 4): bad.append((k, n, "w13_1"))
        if k == 13 and rho == 2 and not meets(q, q + 5): bad.append((k, n, "w13_2"))
        if k == 14 and not meets(q - 1, q + 5): bad.append((k, n, "w14"))
        u, rp = divmod(q, 3)
        main01 = DD(u, (0, 1)) and u >= 1
        if rp == 2 and DD(u, (0, 1, 2)): continue
        if rp < 2 and main01: continue
        if n <= 17: continue
        deg1 = (rp == 0 and inD(u - 1) and not DD(u, (0, 1)) and rho == 1)
        deg2 = (rp == 1 and inD(u + 2) and not DD(u, (0, 1)) and ((k == 13 and rho == 2) or (k == 14 and rho == 1)))
        if not (deg1 or deg2): bad.append((k, n, "Pcase", u, rp))
print("checked n <=", NMAX, "bad:", bad[:20], len(bad))
