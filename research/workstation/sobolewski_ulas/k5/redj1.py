import sys
from flint import fmpz_mat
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
    B=fmpz_mat(n+1,n+1,[ (A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return -B.det()
def G1(m):
    return mat(m+1,lambda i,j: 1+nu(i+j+2) if j<m else 1).det()
cnt=0
for q in range(1,Q):
    D=mat(q,lambda i,j:1+nu(i+j+1)).det(); D1=mat(q,lambda i,j:1+nu(i+j+2)).det()
    T=adjsum(mat(q,lambda i,j:s(i+j+1))); g=G1(q-1)
    for k in range(3,b):
        dm=mat(b*q-1,lambda i,j:s(i+j+k)).det()
        F=c**((b-1)*q-2)*D**(b-k)*D1**(k-3)*T*g*g
        assert dm==F or dm==-F,(q,k,dm,F); cnt+=1
print('j=1 formula ok b=%d cases=%d'%(b,cnt))
