import sys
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
def mat(n,f): return fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
def adjsum(A):
    n=A.nrows()
    if n==0: return 0
    B=fmpz_mat(n+1,n+1,[ (A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return -B.det()
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
for q in range(1,Q):
    if not inD(q-1): continue
    T1=adjsum(mat(q-1,lambda i,j:s(i+j+1))) if q>1 else 0; T=adjsum(mat(q,lambda i,j:s(i+j+1)))
    D1=mat(q-1,lambda i,j:1+nu(i+j+1)).det(); D=mat(q,lambda i,j:1+nu(i+j+1)).det()
    S1=adjsum(mat(q-1,lambda i,j:1+nu(i+j+1))); S=adjsum(mat(q,lambda i,j:1+nu(i+j+1)))
    h1=mat(q-1,lambda i,j:s(i+j+1)).det(); h=mat(q,lambda i,j:s(i+j+1)).det()
    print(q,'T_{q-1}/T_q=',fmpq(int(T1),int(T)),' D_{q-1}/(cD_q)=',fmpq(int(D1),int(c*D)),' sum=',fmpq(int(T1),int(T))+fmpq(int(D1),int(c*D)), 'sig_{q-1}',fmpq(int(S1),int(D1)),'sig_q',fmpq(int(S),int(D)),'th_{q-1}',fmpq(int(h1),int(T1)) if T1 else None,'th_q',fmpq(int(h),int(T)))
