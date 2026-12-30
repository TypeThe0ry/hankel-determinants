import sys
from flint import fmpz_mat
b=int(sys.argv[1]); N=int(sys.argv[2])
def nu(x):
    k=0
    while x%b==0: x//=b;k+=1
    return k
def inD(x):
    if x<0: return False
    while x:
        if x%b not in (0,b-1): return False
        x//=b
    return True
bad=[]
for n in range(0,N):
    d=fmpz_mat(n,n,[1+nu(i+j+3) for i in range(n) for j in range(n)]).det() if n else 1
    near=[t for t in range(-3,4) if inD(n+t)]
    print(n, 'nonzero' if d!=0 else 'ZERO', near)
