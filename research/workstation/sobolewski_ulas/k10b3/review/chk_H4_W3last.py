import sys
from base import *
from flint import fmpq

U = int(sys.argv[1]) if len(sys.argv) > 1 else 40
c = 2
D1, S1, G1 = W1.h, W1.T, W1.gam
hh, hT, hg = H2.h, H2.T, H2.gam
h4, T4, g4 = H4.h, H4.T, H4.gam
D3, S3, G3 = W3.h, W3.T, W3.gam

def sig1(n): return fmpq(S1(n), D1(n))
def hPhi(u): return D1(u)*hT(u+1) + c*D1(u+1)*hT(u)
def hP2(u, x):  # x fmpq
    return (D1(u)*hh(u+1) + c*D1(u+1)*hh(u) + ((x+1)*D1(u) - 2*S1(u))*hT(u+1)
            + c*((x+1)*D1(u+1) - 2*S1(u+1))*hT(u) - 4*G1(u)*hg(u))
def DuD(u): return inD(u) or inD(u+1)          # u in D u (D-1)
def Dpm(u): return inD(u) or inD(u+1) or inD(u-1)

bad = []
def chk(cond, msg):
    if not cond: bad.append(msg); print("FAIL", msg)

for u in range(0, U+1):
    # (a) exact formulas with signs (-1)^u, (-1)^u, (-1)^{u+1}
    chk(T4(3*u) == (-1)**u * c**(2*u) * D1(u)**2 * hT(u), f"a T3u u={u}")
    chk(T4(3*u+1) == (-1)**u * c**(2*u) * D1(u) * hPhi(u), f"a T3u+1 u={u}")
    chk(T4(3*u+2) == (-1)**(u+1) * c**(2*u+1) * D1(u+1) * hPhi(u), f"a T3u+2 u={u}")
    chk(D1(u)*hT(u)*T4(3*u+1) == hPhi(u)*T4(3*u), f"a rel1 u={u}")
    chk(D1(u)*T4(3*u+2) == -c*D1(u+1)*T4(3*u+1), f"a rel2 u={u}")
    chk(c*D1(u+1)*hT(u+1)*T4(3*u+2) == hPhi(u)*T4(3*u+3), f"a rel3 u={u}")
    # (c) zero sets
    chk((T4(3*u) != 0) == (Dpm(u) and u >= 1), f"c T3u zero-set u={u}")
    chk((T4(3*u+1) != 0) == DuD(u), f"c T3u+1 u={u}")
    chk((T4(3*u+2) != 0) == DuD(u), f"c T3u+2 u={u}")
    if u == 1: print("hatPhi_1 =", hPhi(1))
    # (b),(c) positivity
    s = sig1(u) if D1(u) else None
    if T4(3*u) != 0:
        th = fmpq(h4(3*u), T4(3*u))
        chk(th == fmpq(hh(u), hT(u)) + 2 - fmpq(3, 2)*s, f"b th3u u={u}")
        chk(th > 0, f"c pos3u u={u}")
    if T4(3*u+1) != 0:
        s1 = sig1(u); s2 = sig1(u+1)
        th1 = fmpq(h4(3*u+1), T4(3*u+1)); th2 = fmpq(h4(3*u+2), T4(3*u+2))
        chk(th1 == fmpq(hP2(u, 1 + s1/2), hPhi(u)), f"b th3u+1 u={u}")
        chk(th2 == fmpq(hP2(u, 1 + s2/2), hPhi(u)), f"b th3u+2 u={u}")
        chk(th1 > 0 and th2 > 0, f"c pos u={u}")
        if u <= 1: print("u", u, "theta4_{3u+1},theta4_{3u+2} =", th1, th2)
    # (d)
    if DuD(u) and u >= 1:
        gh = fmpq(G1(u), D1(u)); nu = fmpq(G1(u), D1(u+1))
        chk(g4(3*u) == T4(3*u)*(fmpq(hg(u), hT(u)) + c*gh), f"d g3u u={u}")
        chk(g4(3*u+2) == T4(3*u+3)*(fmpq(hg(u), hT(u+1)) - nu), f"d g3u+2 u={u}")
    if DuD(u) and u == 0:
        print("u=0: T4_0 =", T4(0), " hatT_0 =", hT(0), " gamma4_0 =", g4(0), " gamma4_2=", g4(2), "T4_3=", T4(3))
    # W3last
    if DuD(u):
        s = sig1(u); sp = sig1(u+1)
        gh = fmpq(G1(u), D1(u)); nu = fmpq(G1(u), D1(u+1))
        chk(fmpq(D3(3*u+1), D3(3*u)) == gh**2/(1+3*s), f"W3a1 u={u}")
        chk(fmpq(G3(3*u), D3(3*u)) == gh/(1+3*s), f"W3a2 u={u}")
        chk(fmpq(S3(3*u), D3(3*u)) == 3*s/(1+3*s) and S3(3*u+1) == D3(3*u+1), f"W3a3 u={u}")
        chk(fmpq(D3(3*u+3), D3(3*u+2)) == -(1+3*sp)/nu**2, f"W3b1 u={u}")
        chk(fmpq(G3(3*u+2), D3(3*u+2)) == -1/nu, f"W3b2 u={u}")
        chk(S3(3*u+2) == D3(3*u+2) and fmpq(S3(3*u+3), D3(3*u+3)) == 3*sp/(1+3*sp), f"W3b3 u={u}")
print("U =", U, "failures:", len(bad))
