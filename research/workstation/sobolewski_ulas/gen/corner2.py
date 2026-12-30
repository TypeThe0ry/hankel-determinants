import sys
from flint import fmpz_mat, fmpq_mat
from fractions import Fraction as Fr
b,NM=int(sys.argv[1]),int(sys.argv[2])
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
for d in range(0,NM):
    if not inD(d): continue
    n=d+3
    B=fmpz_mat(n,n,[s(i+j-1) for i in range(n) for j in range(n)])  # s(-1)=0
    A=fmpz_mat(n-1,n-1,[s(i+j+1) for i in range(n-1) for j in range(n-1)])
    H2=fmpz_mat(n-1,n-1,[s(i+j+2) for i in range(n-1) for j in range(n-1)])
    a=int(A.det()); c=int(B.det())
    print(d, 'H1_{d+2}!=0',a!=0,'Hm1_{d+3}!=0',c!=0,'H2_{d+2}!=0',int(H2.det())!=0, 'r^T A^-1 r =', (Fr(-c,a) if a else None))
