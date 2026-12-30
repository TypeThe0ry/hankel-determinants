# iterate the proven-shape recursions for x_q (exact Fractions) and theta increments; inspect p-adic valuations
import sys
from fractions import Fraction as Fr
b,a,Q=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
INF='inf'
def v(p,x):
    if x==0: return 99
    n,dn=x.numerator,x.denominator;k=0
    while n%p==0:n//=p;k+=1
    while dn%p==0:dn//=p;k-=1
    return k
