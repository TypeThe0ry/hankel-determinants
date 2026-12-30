import sys
from flint import fmpz_mat
b=int(sys.argv[1]); NM=int(sys.argv[3]); KS=list(map(int,sys.argv[2].split(',')))
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def inD(n):
    if n<0: return False
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
for k in KS:
    bad=[]
    for n in range(1,NM):
        nz=fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det()!=0
        pred=any(inD(e) for e in range(n-2,n+k+1)) and not (b+3-k<=n%b<=b-2)
        if nz!=pred: bad.append(n)
    print('b=%d k=%d n<%d mismatches:'%(b,k,NM),bad)
