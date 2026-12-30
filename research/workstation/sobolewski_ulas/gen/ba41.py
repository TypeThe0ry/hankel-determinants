# base 4 digit 1: orbit of x=delta/tau, G recursion fit, theta increments
import sys
sys.argv=['x','4','1','40']
exec(open('ba_steps.py').read().split("for rho in range(1,b):")[0])
from fractions import Fraction as Fr
xs={q:Fr(DT[q][0],DT[q][1]) for q in range(1,N+1)}
print('distinct x values (q<=%d):'%N, sorted(set(xs.values()))[:60])
print('min,max',min(xs.values()),max(xs.values()))
def v(p,x):
    x=Fr(x); n,dn=x.numerator,x.denominator; k=0
    if n==0: return 99
    while n%p==0: n//=p;k+=1
    while dn%p==0: dn//=p;k-=1
    return k
for p in (2,3,5): print('v_%d(x) values:'%p, sorted(set(v(p,x) for x in xs.values())))
# G recursion: G_{4q+rho}/ (stuff)
for rho in range(4):
    print('rho',rho,[ (q, GG[4*q+rho], GG[q], GG[q+1] if q+1<len(GG) else None, DT[q], DT[q+1]) for q in range(1,6) if 4*q+rho<len(GG)])
