# Exact check of Proposition 3.2 (H-step) against the determinants of H_n, for n<60.  Usage: python check_H_step.py b a
# H_n reduction for digit-count c (digit a, base b):  det H_n = detZ*detH_{n0} - (w^T adj Z w) S_{n0},  S_n = detZ*S_{n0}
import sys, random, itertools
from flint import fmpz_mat, fmpq_mat, fmpq
b,a=int(sys.argv[1]),int(sys.argv[2])
h=lambda s: 1 if s%b==a else 0
k=lambda s: h(s)-2*h(s-1)+h(s-2)
def Zmat(W,q,rho):
    n=[q+(1 if r<rho else 0) for r in range(b)]
    idx=[(r,i) for r in range(1,b) for i in range(n[r])]
    E=[]
    for (r,i) in idx:
        for (r2,j) in idx:
            s=r+r2; E.append(((1 if s==b else 0)-(1 if s==b+1 else 0))*W[i][j]+k(s))
    N=len(idx); w=[h(r)-h(r-1) for (r,i) in idx]
    return fmpz_mat(N,N,E), w
def dS(M):
    n=M.nrows()
    if n==0: return 1,0
    D=M.det(); return D,(M+fmpz_mat(n,n,[1]*(n*n))).det()-D
def wadjw(M,w):
    n=M.nrows()
    if n==0: return 0
    D=M.det(); return (M+fmpz_mat(n,n,[w[i]*w[j] for i in range(n) for j in range(n)])).det()-D
if __name__=='__main__':
    def c(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    def d(m): return c(m+1)-c(m)
    NN=60; bad=0
    W=[[d(i+j) for j in range(NN)] for i in range(NN)]
    for n in range(2,NN):
        q,rho=divmod(n,b); n0=-(-n//b)
        Z,w=Zmat(W,q,rho); dz=Z.det(); wz=wadjw(Z,w)
        Hn=dS(fmpz_mat(n,n,[c(i+j) for i in range(n) for j in range(n)])); H0=dS(fmpz_mat(n0,n0,[c(i+j) for i in range(n0) for j in range(n0)]))
        if not (Hn[0]==dz*H0[0]-wz*H0[1] and Hn[1]==dz*H0[1]): bad+=1; print('bad',n)
    print('reduction check b=%d a=%d n<%d bad=%d'%(b,a,NN,bad))
