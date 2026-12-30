import sys
from flint import fmpz_mat, fmpq
b=int(sys.argv[1]); c=b-1; Q=int(sys.argv[2]); J=int(sys.argv[3])  # J offset: j=k+J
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
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
for q in range(1,Q):
    if not (inD(q) or inD(q-1)): continue
    Wq=mat(q,lambda i,j:1+nu(i+j+1)); W1p=mat(q-1,lambda i,j:1+nu(i+j+2))
    D=Wq.det(); D1=W1p.det(); Dm=mat(q-1,lambda i,j:1+nu(i+j+1)).det()
    G=mat(q,lambda i,j: 1+nu(i+j+1) if j<q-1 else 1).det()
    H=mat(q,lambda i,j:s(i+j+1)); h=H.det(); T=adjsum(H)
    print('q',q,'D+1' if inD(q-1) else 'D','Dq',D,'Dq-1',Dm,'G_{q-1}',G,'h',h,'T',T,'S',adjsum(Wq),'S1p',adjsum(W1p))
    for k in range(2,b):
        m=b-k; j=k+J
        if j>=b: continue
        d=mat(b*q-j,lambda i,jj:s(i+jj+k)).det()
        base=fmpq(c)**(m*q+(k-1)*(q-1))*D**(m-1)*D1**(k-1)
        print('   k',k,'R=',fmpq(int(d))/base if base!=0 else ('d',d))
