import sys
from flint import fmpz_mat, fmpq
b=int(sys.argv[1]); N=int(sys.argv[2])
def nu(x):
    k=0
    while x%b==0: x//=b;k+=1
    return k
def s(x):
    t=0
    while x: t+=x%b; x//=b
    return t
def inD(x):
    if x<0: return False
    while x:
        if x%b not in (0,b-1): return False
        x//=b
    return True
def adjsum(A):
    n=A.nrows()
    if n==0: return 0
    B=fmpz_mat(n+1,n+1,[ (A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return -B.det()
for n in range(1,N):
    W2=fmpz_mat(n,n,[1+nu(i+j+3) for i in range(n) for j in range(n)])
    H2=fmpz_mat(n,n,[s(i+j+2) for i in range(n) for j in range(n)])
    d2=W2.det(); S2=adjsum(W2); h=H2.det(); T=adjsum(H2)
    print(n, [t for t in range(-3,4) if inD(n+t)], 'W2', 'nz' if d2 else '0', 'sig2', (fmpq(int(S2),int(d2)) if d2 else '-'), '| H2', 'nz' if h else '0', 'T2', 'nz' if T else '0', 'theta2', (float(fmpq(int(h),int(T))) if T and h else '-'))
