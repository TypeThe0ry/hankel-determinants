import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b=int(sys.argv[1]); NM=int(sys.argv[2])
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def inD(n):
    if n<0: return False
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
def d(n,k): return int(fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det()) if n>0 else 1
for e in range(2,NM):
    if not inD(e): continue
    out=[]
    for n in (e,e+1,e+2):
        h0=d(n,0)
        if h0: out.append('u_%d=%s'%(n,Fr(d(n-1,2),h0)))
        else: out.append('u_%d=inf'%n)
    # also theta0 = h0/T0 for reference
    print('e=%d'%e,' '.join(out))
