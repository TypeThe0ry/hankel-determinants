#!/usr/bin/env python3
"""Section 8 (shift by four, bases b >= 4): exact checks of the statements and of the formulas of the proof.

For b = 4..8 and all orders up to a bound:
 (T)  det H^(4)_n != 0 iff one of n-2,...,n+4 lies in D; corank = distance to the nearest such order;
      sign statement of Theorem 1.7;
 (J)  det H^(4)_{N-2} = det H^(0)_N * (I00*I11 - I01^2), I = (H^(0)_N)^{-1};
 (A)  N = bq or bq+1 with H^(0)_N nonsingular: the explicit vector x with H^(0)_N x = e_1 - kappa*1,
      and  minor = kappa^2 (phi*chi - psi^2) < 0;
 (B)  N' = bq+2 (from M = bq+1) and N' = bq+b-1 (from M = b(q+1)), q in D, q >= 1:
      phi' = 0, psi0' = -a_q, psi1' = a_q, minor' = a[xi(2 kappa - a eta) - a(mu+kappa)^2] > 0,
      mu <= -c*kappa, |mu| <= a c/(c-1), eta > (2b-1)/2;  and the value of the minor for N' = b-1;
 (C)  shift two: phi2_n = phi_{n+1} - psi_{n+1}^2/chi_{n+1};  for n = bq-1, bq: the explicit vector with
      H^(2)_n x = e_0 - kappa*1, so psi2 = kappa*phi2, chi2 = kappa*psi2;
      for n = bq-2 (q in D, q>=1) and n = b(q+1)+1 (q in D): H^(2)_n u = 1 with 1^T u = 0 and u_0 < 0;
      for b >= 5, q in D and bq+2 <= n <= bq+b-3: the explicit vector u with H^(2)_n u = 1, u_0 = -a_q;
      phi2_n > 0 if one of n-1, n, n+1 lies in D, and phi2_n = 0, chi2_n < 0 at the other nonsingular orders;
      chi2_n > 0 iff n = 1 or n = 0, b-1 (mod b).
For b = 3 (function base3): the statements, formulas and inequalities of Section 8.1.
Exact rational arithmetic (python-flint).  Usage: python3 check_shift4.py
"""
import sys
from fractions import Fraction as Fr
from flint import fmpq_mat, fmpz_mat
F = lambda x: Fr(int(x.p), int(x.q))

def run(b, NM):
    c = b - 1
    def s(m):
        t = 0
        while m > 0: t += m % b; m //= b
        return t
    def inD(n):
        if n < 0: return False
        while n:
            if n % b not in (0, c): return False
            n //= b
        return True
    def w(m):
        k = 1
        while m % b == 0: m //= b; k += 1
        return k
    S = [s(m) for m in range(2 * NM + 20)]
    H = lambda k, n: fmpq_mat(n, n, [S[i + j + k] for i in range(n) for j in range(n)])
    def idet(k, n):
        return int(fmpz_mat(n, n, [S[i + j + k] for i in range(n) for j in range(n)]).det()) if n else 1
    def rank(k, n):
        return fmpz_mat(n, n, [S[i + j + k] for i in range(n) for j in range(n)]).rank() if n else 0
    Wm = lambda q: fmpq_mat(q, q, [w(i + j + 1) for i in range(q) for j in range(q)])
    col = lambda v: fmpq_mat(len(v), 1, v)
    def alpha(q): return F(Wm(q).solve(col([1] * q))[0, 0])
    def eta_vec(q):
        x = Wm(q).solve(col([1] + [0] * (q - 1))); return [-F(x[i, 0]) / c for i in range(q)]
    def kern(q):   # x^T W_{(q+1) x q} = 0, 1^T x = 1
        if q == 0: return [Fr(1)]
        M = fmpq_mat(q + 1, q + 1, [w(i + j + 1) if j < q else 1 for i in range(q + 1) for j in range(q + 1)])
        x = M.transpose().solve(col([0] * q + [1])); return [F(x[i, 0]) for i in range(q + 1)]
    def gram(k, n, extra=()):
        M = H(k, n); I = M.inv(); u = M.solve(col([1] * n))
        return I, sum(F(u[i, 0]) for i in range(n)), [F(u[i, 0]) for i in range(n)]
    def mulv(k, n, x): return [sum(S[i + j + k] * x[j] for j in range(n)) for i in range(n)]
    good = [n for n in range(NM + 8) if any(inD(e) for e in range(n - 2, n + 5))]
    nd = {n: idet(4, n) for n in range(NM + 1)}
    for n in range(NM + 1):                                                    # (T)
        assert (nd[n] != 0) == (n in good), ('T', b, n)
        if n <= 60: assert n - rank(4, n) == min(abs(n - m) for m in good), ('corank', b, n)
    h0 = {n: idet(0, n) for n in range(NM + 3)}; h2 = {n: idet(2, n) for n in range(NM + 3)}
    G0 = {}
    for N in range(2, NM + 1):
        if h0[N] == 0: continue
        I, phi, u = gram(0, N); G0[N] = (phi, u[0], u[1], F(I[0, 0]), F(I[0, 1]), F(I[1, 1]))
        phi, p0, p1, chi, I01, I11 = G0[N]; minor = chi * I11 - I01 * I01
        assert nd[N - 2] == h0[N] * minor, ('J', b, N)                          # (J)
        hard = N % b in (2, c) and N >= 3
        if N >= 3: assert ((nd[N - 2] > 0) == (h0[N] > 0)) == ((N - 2) % b in (0, b - 3)), ('signthm', b, N)
        assert (minor > 0) == hard and minor != 0, ('sign', b, N)
        q, r = divmod(N, b)
        if r in (0, 1):                                                       # (A)
            et = eta_vec(q); kap = alpha(q) / c; x = [Fr(0)] * N
            for j in range(q): x[b * j + b - 2] = -et[j]; x[b * j + b - 1] = et[j]
            y = mulv(0, N, x)
            assert all(y[i] == (1 if i == 1 else 0) - kap for i in range(N)) and sum(x) == 0 and x[0] == x[1] == 0, ('A', b, N)
            assert p1 == kap * phi and I01 == kap * p0 and I11 == kap * p1 and minor == kap * kap * (phi * chi - p0 * p0), ('A2', b, N)
            assert chi < 0 and phi >= 0 and (phi > 0 or p0 != 0), ('A3', b, N)
    assert G0[b - 1][3] * G0[b - 1][5] - G0[b - 1][4] ** 2 == Fr(1, c) * (Fr(b, 2) - Fr(3, c)), ('base', b)
    nB = 0
    for q in range(1, NM // b):                                                 # (B)
        if not inD(q): continue
        a = kern(q)[0]
        for M, Np, st in ((b * q + 1, b * q + 2, q), (b * (q + 1), b * q + b - 1, q + 1)):
            if M not in G0 or Np not in G0: continue
            phi, p0, p1, chi, I01, I11 = G0[M]; eta = 1 / phi; mu = p0 / phi; xi = chi - p0 * p0 / phi; kap = alpha(st) / c
            phi2, q0, q1, chi2, J01, J11 = G0[Np]
            assert phi2 == 0 and q0 == -a and q1 == a, ('B1', b, q)
            assert chi2 * J11 - J01 ** 2 == a * (xi * (2 * kap - a * eta) - a * (mu + kap) ** 2), ('B2', b, q)
            assert mu <= -c * kap and -mu <= a * Fr(c, c - 1) and eta > Fr(2 * b - 1, 2) and chi < 0, ('B3', b, q)
            nB += 1
    nC = 0
    for n in range(1, NM):                                                     # (C)
        if h2[n] == 0: continue
        I, phi, u = gram(2, n); chi2 = F(I[0, 0]); psi2 = u[0]
        if n + 1 in G0:
            f, p0, _, ch, _, _ = G0[n + 1]; assert phi == f - p0 * p0 / ch, ('C1', b, n)
        assert chi2 * h2[n] == nd[n - 1], ('C0', b, n)
        q, r = divmod(n + 1, b)
        if r in (0, 1) and q >= 1 and (inD(q) or inD(q - 1)):                 # n = bq-1 or bq
            et = eta_vec(q); kap = alpha(q) / c; x = [Fr(0)] * n
            for j in range(q): x[b * j + b - 3] = -et[j]; x[b * j + b - 2] = et[j]
            y = mulv(2, n, x)
            assert all(y[i] == (1 if i == 0 else 0) - kap for i in range(n)) and sum(x) == 0 and x[0] == 0, ('C2', b, n)
            assert psi2 == kap * phi and chi2 == kap * psi2 and phi > 0 and chi2 > 0, ('C3', b, n)
        ex = None
        if (n + 2) % b == 0 and inD((n + 2) // b): ex = 'alpha'               # n = bq-2
        elif n % b == 1 and n > 1 and inD(n // b - 1): ex = 'beta'             # n = b(q+1)+1
        if ex:
            assert phi == 0 and psi2 < 0 and all(v == 1 for v in mulv(2, n, u)), ('C4', b, n); nC += 1
        q, r = divmod(n, b)
        if b >= 5 and inD(q) and 2 <= r <= b - 3:                              # n = bq+2,...,bq+b-3: explicit vector
            x = kern(q); v = [Fr(0)] * n
            for j in range(q + 1): v[b * j] = -x[j]; v[b * j + 1] = x[j]
            assert all(t == 1 for t in mulv(2, n, v)) and v == u and phi == 0 and psi2 == -x[0] < 0, ('C6', b, n); nC += 1
        near = any(inD(e) for e in (n - 1, n, n + 1))
        if not near:
            assert (inD(n + 2) or inD(n - 2)) and phi == 0 and chi2 < 0, ('C5', b, n)
        else:
            assert phi > 0, ('C7', b, n)
        assert (chi2 > 0) == (n == 1 or n % b in (0, c)), ('rule', b, n)
    print('b=%d: orders up to %d: (T),(J),(A) ok; (B) at %d pairs; (C) ok, %d explicit orders' % (b, NM, nB, nC)); sys.stdout.flush()

def base3():
    """Section 8.1 (b = 3): Lemmas 8.7, 8.8, Proposition 8.9, Lemma 8.10, Proposition 8.11, Theorem 1.7."""
    b = 3; c = 2; NM = 124
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def w(m):
        k=1
        while m%b==0: m//=b; k+=1
        return k
    def inD(n):
        if n<0: return False
        while n:
            if n%b==1: return False
            n//=b
        return True
    col=lambda v: fmpq_mat(len(v),1,v)
    def Wi(q): return fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]).inv()
    def gw(q):
        I=Wi(q); return sum(F(I[i,j]) for i in range(q) for j in range(q)), sum(F(I[0,j]) for j in range(q)), F(I[0,0])
    def kern0(q):
        if q==0: return Fr(1)
        M=fmpq_mat(q+1,q+1,[w(i+j+1) if j<q else 1 for i in range(q+1) for j in range(q+1)])
        return F(M.transpose().solve(col([0]*q+[1]))[0,0])
    G={}
    for N in range(2,NM+1):
        if not any(inD(N-t) for t in (0,1,2)): continue
        M=fmpq_mat(N,N,[s(i+j) for i in range(N) for j in range(N)]); I=M.inv(); u=M.solve(col([1]*N))
        G[N]=(sum(F(u[i,0]) for i in range(N)),F(u[0,0]),F(u[1,0]),F(I[0,0]),F(I[0,1]),F(I[1,1]))
    mm=lambda N: G[N][3]*G[N][5]-G[N][4]**2
    n1=n2=n3=0
    for N in sorted(G):
        if N<3: continue
        phi,psi,psi1,chi,io,chi1=G[N]; m=mm(N); q,r=divmod(N,3)
        assert chi<0
        assert (m<0)==(N%9 in (3,4,6,7)) and m!=0, ('rule',N)
        # sign statement of Theorem 1.7: n = N-2
        assert (m<0)==((N-2)%9 in (1,2,4,5))
        if r<2:
            sg,al,be=gw(q); kap=al/2
            assert psi1==kap*phi and io==kap*psi and chi1==kap*kap*phi+be/2 and m==kap*kap*(phi*chi-psi*psi)+chi*be/2, ('easy',N)
            assert (be>0)==(q%3!=0)
            if q%3==0:
                S=1+3*gw(q//3)[0]; assert S>3
                assert psi*psi<(-chi)*(2*S-phi), ('ineq',N)
                if phi==0: assert -chi>psi*psi/2, ('step2',N)
                else:
                    eta=1/phi; mu=psi/phi; xi=chi-psi*psi/phi
                    assert mu*mu<=Fr(9,10)*(-xi*eta) and eta>Fr(5,2), ('margin',N)
            n1+=1
        else:
            assert inD(q) and phi==0
            a=kern0(q); assert psi==-a and psi1==a
            qs=q if q%3==0 else q+1; M=3*q+1 if q%3==0 else 3*(q+1)
            if M not in G: continue
            f,p0,p1,ch,_,_=G[M]; eta=1/f; mu=p0/f; xi=ch-p0*p0/f; sg,al,be=gw(qs); kap=al/2
            Fv=a*(xi*(2*kap-a*eta)-a*(mu+kap)**2)
            assert be<0 and m==Fv+(be/2)*(ch-(a+p0)**2/f), ('hard',N)
            assert Fv>0 and -mu>=2*kap and a*eta>=Fr(4,3)*(-mu) and eta>Fr(5,2), ('hardineq',N,float(Fv))
            assert -mu<a+al and (al<=a/2 if qs==q else al<a/6), ('mubound',N)
            n2+=1
    # shift-two side
    def H2(n): return fmpq_mat(n,n,[s(i+j+2) for i in range(n) for j in range(n)])
    def t2(n):
        M=H2(n); I=M.inv(); u=M.solve(col([1]*n)); return sum(F(u[i,0]) for i in range(n)),F(u[0,0]),F(I[0,0])
    for q in range(0,NM//3-1):
        if not inD(q): continue
        for kind in ('alpha','beta'):
            if kind=='alpha':
                if q<1: continue
                n=3*q-2; n_=3*q-1; qq=q
            else:
                n=3*(q+1)+1; n_=3*(q+1); qq=q+1
            if n_+1 not in G: continue
            f,p,x=t2(n); f_,p_,x_=t2(n_); sg,al,be=gw(qq); kap=al/2
            assert f==0 and p<0, (kind,q)
            assert f_>0 and p_==kap*f_ and x_==kap*kap*f_+be/2, ('tildec',kind,q)
            assert x_==mm(n_+1)/G[n_+1][3] and f_==G[n_+1][0]-G[n_+1][1]**2/G[n_+1][3]
            assert x==x_-(p-p_)**2/f_ and x<0, ('chit',kind,q)
            if mm(n_+1)<0:
                a=-p; assert be>0 and sg==1 and al==a and a*a/f_==-G[n_+1][3], ('ident',kind,q)
                base=q if kind=='alpha' else q+2
                assert x==-( -G[base][3]+a*a/2 ) if base in G else True, ('final',kind,q)
            n3+=1
    # theorem
    good=[n for n in range(NM+8) if any(inD(e) for e in range(n-2,n+5))]
    for n in range(NM-2):
        d=fmpz_mat(n,n,[s(i+j+4) for i in range(n) for j in range(n)]).det() if n else 1
        assert (d!=0)==(n in good), ('T',n)
    print('b=3: orders up to %d: Lemma 8.7 at %d orders, Lemma 8.8 at %d orders, Proposition 8.11 at %d orders, theorem ok' % (NM, n1, n2, n3))


for b, NM in ((4, 132), (5, 130), (6, 80), (7, 60), (8, 70)):
    run(b, NM)
base3()
print('ALL CHECKS PASSED')
