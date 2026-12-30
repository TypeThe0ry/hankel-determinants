import sys
from flint import fmpz_mat, fmpq
b=int(sys.argv[1]); c=b-1
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def nu(m):
    k=0
    while m%b==0: m//=b;k+=1
    return k
def mat(n,f): return fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
for q in [x for x in range(1,25) if inD(x)][:3]:
    D=[mat(m,lambda i,j:1+nu(i+j+1)).det() for m in (q,q+1)]
    D1=[mat(m,lambda i,j:1+nu(i+j+2)).det() for m in (q,q+1)]
    h1=[mat(m,lambda i,j:s(i+j+1)).det() for m in (q,q+1)]
    print('q',q,'D',D,'D1',D1,'h1',h1)
    for k in range(1,b):
        d0=mat(b*q,lambda i,j:s(i+j+k)).det(); d1=mat(b*q+1,lambda i,j:s(i+j+k)).det(); dm=mat(b*q-1,lambda i,j:s(i+j+k)).det()
        print('  k',k,'ratio(bq+1)/(bq)=',fmpq(int(d1),int(d0)),' ratio(bq-1)/(bq)=',fmpq(int(dm),int(d0)))
