from fractions import Fraction as Fr
import sys
from flint import fmpz_mat
b,a=5,1
Q=int(sys.argv[1])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dt(q):
    if q==0: return (1,0)
    M=fmpz_mat(q,q,[d(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D, int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
X={q:(Fr(*dt(q)) if dt(q)[1] else 'inf') for q in range(1,Q)}
def v(p,x):
    if x==0: return 99
    n,dn=x.numerator,x.denominator;k=0
    while n%p==0:n//=p;k+=1
    while dn%p==0:dn//=p;k-=1
    return k
for q in range(1,Q):
    x=X[q]; print(q, x, '' if x=='inf' else (v(5,x),v(2,x),v(3,x),float(x)))
