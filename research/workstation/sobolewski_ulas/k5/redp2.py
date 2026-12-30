import sys, math
from flint import fmpz_mat, fmpq
b=int(sys.argv[1]); c=b-1; Q=int(sys.argv[2])
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def nu(m):
    k=0
    while m%b==0: m//=b;k+=1
    return k
def mat(n,f,m=None):
    m=n if m is None else m
    return fmpz_mat(n,m,[f(i,j) for i in range(n) for j in range(m)])
def adjsum(A):
    n=A.nrows()
    if n==0: return 0
    B=fmpz_mat(n+1,n+1,[ (A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return -B.det()
W=lambda i,j:1+nu(i+j+1); W1=lambda i,j:1+nu(i+j+2); H=lambda i,j:s(i+j+1)
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
for q in range(0,Q):
    if not inD(q): continue
    Dq=mat(q,W).det(); Dn=mat(q+1,W).det(); Gq=mat(q+1,lambda i,j: W(i,j) if j<q else 1).det()
    Tq=adjsum(mat(q,H)); Tn=adjsum(mat(q+1,H)); Phi=Dq*Tn+c*Dn*Tq
    D1=mat(q,W1).det()
    for k in range(3,b):
        m=b-k
        if m<3: continue
        for rho in sorted(set([2,m-1])):
            p=q if rho==2 else q+1
            Dp=Dq if rho==2 else Dn
            d=mat(b*q+rho,lambda i,j:s(i+j+k)).det()
            base=D1**(k-1)*Dp**(m-3)*Gq*Gq*Phi
            r=fmpq(int(d),int(base))
            print(q,'k',k,'rho',rho,'ratio',r,'log_c',round(math.log(abs(float(r)),c),6))
