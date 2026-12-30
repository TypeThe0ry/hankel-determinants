# ternary digit-1 count: checks of the analogous recursions
import sys
from fractions import Fraction as F
from flint import fmpz_mat
def c(m):
    k=0
    while m: k+=(m%3==1); m//=3
    return k
def d(m): return c(m+1)-c(m)
def det(f,n,c0=0): return int(fmpz_mat(n,n,[f(i+j)+c0 for i in range(n) for j in range(n)]).det()) if n else 1
def G(q): return int(fmpz_mat(q+1,q+1,[(d(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det()) if q else 1
NM=int(sys.argv[1]) if len(sys.argv)>1 else 100
bad=0
for m in range(3000):
    if d(3*m)!=1 or d(3*m+1)!=-1 or d(3*m+2)!=d(m): bad+=1
H={n:det(c,n) for n in range(1,NM+1)}; S={n:det(c,n,1)-H[n] for n in range(1,NM+1)}
QM=NM//3+2
dl={q:det(d,q) for q in range(QM+1)}; ta={q:det(d,q,1)-dl[q] for q in range(QM+1)}; Gs={q:G(q) for q in range(NM)}
N=lambda q: dl[q]**2+3*ta[q]**2
for n in range(1,NM+1):
    if (H[n]==0)!=(n==1): bad+=1; print('zero set',n)
    if S[n]==0 or abs(S[n])!=abs(Gs[n-1]): bad+=1; print('S',n)
    if n>=2:
        q,r=divmod(n,3); n0=-(-n//3)
        th=F(H[n],S[n]); th0=F(H[n0],S[n0])
        if r in (0,1): ok = th==th0+F(ta[q]*(dl[q]+ta[q]),N(q)) and S[n]==(-1)**q*N(q)*S[n0]
        else:          ok = th==th0+F(1,2) and S[n]==-2*(-1)**q*Gs[q]**2*S[n0]
        if not ok: bad+=1; print('theta/S recursion',n, th-th0)
for q in range(1,QM-1):
    for r in (0,1,2):
        m=3*q+r
        if m>QM: continue
        vals=[det(d,m,cc) for cc in (0,1,2)]
        if r==0: cands=[[e*(dl[q]+3*cc*ta[q])*N(q) for cc in (0,1,2)] for e in (1,-1)]
        else:
            p=q if r==1 else q+1
            cands=[[Gs[q]**2*(e1*(1+cc)*dl[p]+e2*(3*cc-1)*ta[p]) for cc in (0,1,2)] for e1 in (1,-1) for e2 in (1,-1)]
            print(m,[k for k,cd in enumerate(cands) if cd==vals], dl[p],ta[p])
        if vals not in cands: bad+=1; print('D-system',m)
for q in range(1,QM+1):
    if ta[q]==0 or not (-1<F(dl[q],ta[q])<=1): bad+=1; print('invariant',q)
print('NMAX =',NM,' failures:',bad)
