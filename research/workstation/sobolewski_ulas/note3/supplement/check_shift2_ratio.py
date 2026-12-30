# Theorem 6.3: chi_n = det H^(2)_{n-1} / det H^(0)_n is negative whenever det H^(0)_n != 0, 2 <= n <= 80, bases 3..7;
# also the Desnanot-Jacobi relation chi_{n+1} = chi_n + (h1_n)^2/(h0_n h0_{n+1}).
from flint import fmpz_mat
from fractions import Fraction as Fr
for b in (3,4,5,6,7):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    S=[s(m) for m in range(200)]
    det=lambda n,k: int(fmpz_mat(n,n,[S[i+j+k] for i in range(n) for j in range(n)]).det()) if n>0 else 1
    N=80; h0=[det(n,0) for n in range(N+2)]; h1=[det(n,1) for n in range(N+2)]; h2=[det(n,2) for n in range(N+1)]
    neg=all(Fr(h2[n-1],h0[n])<0 for n in range(2,N+1) if h0[n])
    rel=all(Fr(h2[n],h0[n+1])==Fr(h2[n-1],h0[n])+Fr(h1[n]**2,h0[n]*h0[n+1]) for n in range(1,N) if h0[n] and h0[n+1])
    print('b=%d: chi_n<0 for all nonsingular n in [2,%d]: %s; relation: %s'%(b,N,neg,rel))
