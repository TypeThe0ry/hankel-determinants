"""Exact check of the identities printed by identities.py against determinants of the actual matrices
(D_{bq+rho} and the matrix Z of the H-step built from the actual d), for q < QMAX.  Usage: python check_identities.py b a QMAX"""
import sys, sympy as sp
from flint import fmpz_mat
from identities import data, detM, to_inv, d0,t0,d1,t1
b,a,QMAX=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dS(M,v=None):
    n=M.nrows()
    if n==0: return 1,0
    D=int(M.det()); V=[1]*n if v is None else v
    return D,int((M+fmpz_mat(n,n,[V[i]*V[j] for i in range(n) for j in range(n)])).det())-D
def Dq(n): return fmpz_mat(n,n,[d(i+j) for i in range(n) for j in range(n)])
PD,KD,PZ,KZ,w=data(b,a)
h=lambda s: 1 if s%b==a else 0
bad=0; cnt=0
for rho in range(b):
    T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
    dd=to_inv(detM(PD,KD,T),b); tt=sp.expand(to_inv(detM(PD,KD+sp.ones(b,b),T),b)-dd)
    dz=to_inv(detM(PZ,KZ,TZ),b-1); wz=sp.expand(to_inv(detM(PZ,KZ+w*w.T,TZ),b-1)-dz)
    for q in range(0,QMAX):
        if b*q+rho==0: continue
        I0=dS(Dq(q)); I1=dS(Dq(q+1)); sub={d0:I0[0],t0:I0[1],d1:I1[0],t1:I1[1]}
        sD=PD.det()**(q+1); sZ=PZ.det()**(q+1)
        lhs=dS(Dq(b*q+rho))
        # Z from actual d
        n=[q+(1 if r<rho else 0) for r in range(b)]
        idx=[(r,i) for r in range(1,b) for i in range(n[r])]
        Z=fmpz_mat(len(idx),len(idx),[int(PZ[r-1,s-1])*d(i+j)+int(KZ[r-1,s-1]) for (r,i) in idx for (s,j) in idx])
        wv=[int(w[r-1]) for (r,i) in idx]
        lz=dS(Z,wv)
        ok=(lhs[0]==sD*dd.subs(sub) and lhs[1]==sD*tt.subs(sub) and lz[0]==sZ*dz.subs(sub) and lz[1]==sZ*wz.subs(sub))
        cnt+=1
        if not ok: bad+=1; print('MISMATCH rho',rho,'q',q)
print('b=%d a=%d: %d cases (q<%d), mismatches %d'%(b,a,cnt,QMAX,bad))
