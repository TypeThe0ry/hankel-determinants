from sympy import cyclotomic_poly, resultant, symbols, totient, lcm
import math
x=symbols('x')
for d in (2,3,4,6):
  Phi=cyclotomic_poly(d,x); ph=int(totient(d))
  for L in (26,28,30,32):
    D=1
    for lam in range(1,L+1):
      N=abs(int(resultant(Phi, x**lam-2**lam, x)))
      D=lcm(D,N)
    bits=ph*(math.log2(L)+math.log2(D))
    print(d,L,'need bits',round(bits),'primes(61b) >=',math.ceil(bits/60.9))
