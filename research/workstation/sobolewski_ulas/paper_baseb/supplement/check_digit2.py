# Exact checks for the note on the ternary digit-2 counting sequence c(m).
#   d(m) = c(m+1) - c(m);  H_n = det[c(i+j)]_{i,j<n};  S_n = 1^T adj(H_n) 1;
#   delta_q = det[d(i+j)]_{i,j<q};  tau_q = 1^T adj(D_q) 1;  G_q = det[ D_{(q+1) x q} | 1 ];  N_q = delta^2 - 3 delta tau + 3 tau^2.
# Usage: python3 check_digit2.py [NMAX]   (default 100)
import sys
from fractions import Fraction as F
from flint import fmpz_mat, fmpz
def c(m):
    k=0
    while m: k+=(m%3==2); m//=3
    return k
def d(m): return c(m+1)-c(m)
def det(f,n,c0=0): return int(fmpz_mat(n,n,[f(i+j)+c0 for i in range(n) for j in range(n)]).det()) if n else 1
def G(q): return int(fmpz_mat(q+1,q+1,[(d(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det()) if q else 1
NM=int(sys.argv[1]) if len(sys.argv)>1 else 100
bad=0
# recursion of d
for m in range(3000):
    if d(3*m)!=0 or d(3*m+1)!=1 or d(3*m+2)!=d(m)-1: bad+=1
H={n:det(c,n) for n in range(1,NM+1)}; S={n:det(c,n,1)-H[n] for n in range(1,NM+1)}
QM=NM//3+2
dl={q:det(d,q) for q in range(QM+1)}; ta={q:det(d,q,1)-dl[q] for q in range(QM+1)}; Gs={q:G(q) for q in range(NM)}
N=lambda q: dl[q]**2-3*dl[q]*ta[q]+3*ta[q]**2
pw=[3**k for k in range(12)]
for n in range(1,NM+1):
    # Theorem 1: zero set
    if (H[n]==0)!=((2*n-1) in pw): bad+=1; print('zero set',n)
    if S[n]==0 or abs(S[n])!=abs(Gs[n-1]): bad+=1; print('S',n)
    if n>=2:
        q,r=divmod(n,3); n0=-(-n//3)
        th=F(H[n],S[n]); th0=F(H[n0],S[n0])
        if r in (0,1): ok = th==th0+F(ta[q]**2,N(q)) and S[n]==(-1)**q*N(q)*S[n0]
        else:          ok = th==th0 and S[n]==(-1)**q*Gs[q]**2*S[n0]
        if not ok: bad+=1; print('theta/S recursion',n)
# Proposition (D-system): det[d(i+j)+c] at c = 0,1,2 against the linear forms, one common sign
for q in range(1,QM-1):
    for r in (0,1,2):
        m=3*q+r
        if m>QM: continue
        vals=[det(d,m,cc) for cc in (0,1,2)]
        if r==0: cands=[[e*(dl[q]+3*cc*ta[q])*N(q) for cc in (0,1,2)] for e in (1,-1)]
        else:
            p=q if r==1 else q+1
            cands=[[Gs[q]**2*(e1*cc*dl[p]+e2*(3*cc+1)*ta[p]) for cc in (0,1,2)] for e1 in (1,-1) for e2 in (1,-1)]
        if vals not in cands: bad+=1; print('D-system',m)
for q in range(1,QM+1):
    if ta[q]==0 or abs(dl[q])>abs(ta[q]): bad+=1; print('invariant',q)
print('NMAX =',NM,' failures:',bad)
