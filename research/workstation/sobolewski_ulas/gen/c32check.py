# Checks for the ternary digit-2 count c: theta_n = H_n/S_n recursion and S recursion, exact arithmetic.
from c32 import *
from fractions import Fraction as F
NM=100
H={};S={}
for n in range(1,NM+1): H[n],S[n]=info(c,n)
I={q:info(d,q) for q in range(0,NM//3+3)}
def G(q): return int(fmpz_mat(q+1,q+1,[ (d(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det()) if q else 1
bad=0
for n in range(2,NM+1):
    q,r=divmod(n,3); n0=-(-n//3)
    de,ta=I[q]; N=de*de-3*de*ta+3*ta*ta
    if S[n]==0 or S[n0]==0: bad+=1; print('S zero',n); continue
    th=F(H[n],S[n]); th0=F(H[n0],S[n0])
    if r in (0,1):
        ok = th==th0+F(ta*ta,N) and abs(S[n])==abs(N*S[n0])
    else:
        g=G(q); ok = th==th0 and abs(S[n])==abs(g*g*S[n0])
    if abs(S[n])!=abs(G(n-1)): ok=False
    if (H[n]==0)!=( (2*n-1) in (1,3,9,27,81,243)): ok=False
    if not ok: bad+=1; print('bad',n)
    # invariant 0 <= delta/tau < 1/2
    if n<=NM//3:
        de,ta=I[n]
        if ta==0 or not (0<=F(de,ta)<F(1,2)): bad+=1; print('rho bad',n)
print('n up to',NM,'failures',bad)
