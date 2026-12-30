import sys,time
from flint import fmpz_mat, fmpq
b=3
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def mbar(M):
    H=fmpz_mat(M,M,[s(i+j+1) for i in range(M) for j in range(M)])
    E=fmpz_mat(M,2,[1 if (i==j) else 0 for i in range(M) for j in range(2)])
    X=H.solve(E)
    return X[0,0]*X[1,1]-X[0,1]*X[1,0]
for M in map(int,sys.argv[1:]):
    t=time.time(); m=mbar(M); print(M, float(m), '%.1fs'%(time.time()-t), flush=True)
