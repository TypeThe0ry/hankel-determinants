from h import *
from flint import fmpq_mat
a=seq(8000)
def ker(n,k,t):
    M=fmpz_mat(n,n,[a[k+i+j]+t for i in range(n) for j in range(n)])
    X,nul=M.nullspace()
    return nul,[[int(X[i,j]) for i in range(n)] for j in range(nul)]
for (n,k,t) in [(11,189,2),(11,317,2),(11,893,2),(10,22,-6),(10,174,-6),(15,None,-3)]:
    if k is None:
        k=next(k for k in range(1500) if fmpz_mat(n,n,[a[k+i+j]+t for i in range(n) for j in range(n)]).det()==0)
    print(n,k,t,''.join(map(str,a[k:k+2*n-1])),ker(n,k,t))
