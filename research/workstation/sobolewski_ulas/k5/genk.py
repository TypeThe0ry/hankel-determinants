import sys
from flint import fmpz_mat
b=int(sys.argv[1]); k=int(sys.argv[2]); NM=int(sys.argv[3])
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
nz=[n for n in range(1,NM) if fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det()!=0]
print('b=%d k=%d nonsingular n<%d:'%(b,k,NM))
D=[d for d in range(NM+k) if inD(d)]
print('D:',D)
print(nz)
