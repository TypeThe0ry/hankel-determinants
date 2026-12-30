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
for q in range(1,Q):
    if not(inD(q) or inD(q-1)): continue
    Dq=mat(q,W).det(); Dn=mat(q+1,W).det(); Gq=mat(q+1,lambda i,j: W(i,j) if j<q else 1).det()
    hq=mat(q,H).det(); hn=mat(q+1,H).det(); Tq=adjsum(mat(q,H)); Tn=adjsum(mat(q+1,H))
    gq=mat(q+1,lambda i,j: H(i,j) if j<q else 1).det()
    D1=mat(q,W1).det(); S1=adjsum(mat(q,W1)); Sq=adjsum(mat(q,W))
    sig=fmpq(int(Sq),int(Dq)); sig1=fmpq(int(S1),int(D1))
    g=fmpq(int(Gq),int(Dq)); de=fmpq(int(Dn),int(Dq))
    for k in range(3,b):
        m=b-k
        tau=(sig*m*(m+1)-sig1*k*(k-1))/(2*c); lam=b-k-tau
        Psi=hn+lam*Tn+c*de*(hq+lam*Tq)-2*m*g*gq-m*m*g*g*Tq
        d=mat(b*q+1,lambda i,j:s(i+j+k)).det()
        base=fmpq(int(Dq))**(m)*fmpq(int(D1))**(k-1)*Psi
        r=fmpq(int(d))/base
        print(q,'D' if inD(q) else 'D+1','k',k,'ratio',r,'log_c',round(math.log(abs(float(r)),c),6), 'sign(Psi*T_{q+1}... )', 'Psi>0' if Psi>0 else 'Psi<0')
