from fractions import Fraction as F
import random
from closed import levels
from sympy import Matrix, Rational
random.seed(7)
def sw(n,w):
    n=int(n); return sum((w[j] for j in range(n.bit_length()) if (n>>j)&1),F(0))
def closedw(n,w):
    G=F(1); R=F(0)
    for k,r,typ,E,c in levels(n):
        u=(w[k+r]-2**r*w[k])/2**(r-1)
        G*=c*u**E; R+=w[k]**2/u
    return (-1)**n*G*R
ok=True
for trial in range(3):
    w=[F(random.randint(-9,9),random.randint(1,5)) for _ in range(12)]
    for n in range(2,34):
        M=Matrix(n,n,lambda i,j: Rational(sw(i+j,w).numerator,sw(i+j,w).denominator))
        d=M.det(method='bareiss')
        try: c=closedw(n,w)
        except ZeroDivisionError: continue
        if F(int(d.p),int(d.q))!=c: ok=False; print('FAIL',trial,n)
print('general-weight closed form matches, n<=33, 3 random weight vectors:',ok)
