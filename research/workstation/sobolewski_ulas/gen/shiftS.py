import sys
from flint import fmpz_mat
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
for k in range(0,9):
    ns=[n for n in range(0,NM+1) if fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det()!=0]
    pred=[n for n in range(0,NM+1) if n<2 or any(inD(e) for e in range(n-2,n+k+1))]
    extra=[n for n in ns if n not in pred]; miss=[n for n in pred if n not in ns]
    print('b=%d k=%d: nonsingular but not predicted %s ; predicted but singular %s'%(b,k,extra,miss))
