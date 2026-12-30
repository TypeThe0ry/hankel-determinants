import sys
from fractions import Fraction
f=sys.argv[1]; Z={}
for line in open(f):
    m,c,acc=map(int,line.split()); Z[m]=c
L=max(Z); I={}
for m in range(1,L+1):
    I[m]=Z[m]-sum(I[j]*Z[m-j] for j in range(1,m))
neg=[m for m in I if I[m]<0]
# root x0 of sum I_m x^m = 1 by bisection, with exact rationals at the end
def F(x): return sum(I[m]*x**m for m in I)-1
lo,hi=Fraction(0),Fraction(1)
for _ in range(60):
    mid=(lo+hi)/2
    if F(mid)>0: hi=mid
    else: lo=mid
import math
print(f,'L',L,'neg',neg,'I_last',[I[m] for m in range(L-3,L+1)])
print(' x0 in [%.6f,%.6f]  alpha >= %s'%(float(lo),float(hi),math.floor(-math.log2(float(hi))*1e4)/1e4))
print(' gcd support', math.gcd(*[m for m in I if I[m]>0]))
