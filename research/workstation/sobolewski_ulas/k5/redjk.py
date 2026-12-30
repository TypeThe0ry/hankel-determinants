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
def mat(n,f,m=None):
    m=n if m is None else m
    return fmpz_mat(n,m,[f(i,j) for i in range(n) for j in range(m)])
def adjsum(A):
    n=A.nrows()
    B=fmpz_mat(n+1,n+1,[ (A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return -B.det()
def G1(m): return mat(m+1,lambda i,j: 1+nu(i+j+2) if j<m else 1).det()
import math
for q in range(1,Q):
    Wq=mat(q,lambda i,j:1+nu(i+j+1)); W1p=mat(q-1,lambda i,j:1+nu(i+j+2)); H=mat(q,lambda i,j:s(i+j+1))
    D=Wq.det(); D1=W1p.det(); T=adjsum(H); h=H.det(); S=adjsum(Wq); S1=adjsum(W1p) if q>1 else 0; g=G1(q-1)
    for k in range(3,b):
        m=b-k
        # j=k-2
        if k>=4:
            d=mat(b*q-(k-2),lambda i,jj:s(i+jj+k)).det()
            base=D**m*D1**(k-3)*T*g*g
            if base!=0:
                r=fmpq(int(d),int(base)); print('j=k-2 q',q,'k',k,'ratio',r, 'log_c',math.log(abs(float(r)),c) if r!=0 else None)
            else: print('j=k-2 q',q,'k',k,'base0 d=',d)
        # j=k-1 rational check
        if D!=0 and D1!=0 and h!=0:
            d=mat(b*q-(k-1),lambda i,jj:s(i+jj+k)).det()
            sig=fmpq(int(S),int(D)); sig1=fmpq(int(S1),int(D1)); ph=fmpq(int(T),int(h))
            tau=(sig*m*(m+1)-sig1*k*(k-1))/(2*c)
            F=fmpq(c)**(m*q+(k-1)*(q-1))*D**m*D1**(k-1)*h*(1+(b-k-tau)*ph)
            print('j=k-1 q',q,'k',k,'ok' if F==d or F==-d else ('BAD',d,F))
