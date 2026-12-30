import sys
from flint import fmpz_mat, fmpq_mat, fmpq
b=int(sys.argv[1]); c=b-1; Q=int(sys.argv[2])
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def nu(m):
    k=0
    while m%b==0: m//=b;k+=1
    return k
def mat(n,f): return fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
for q in range(2,Q):
    if not inD(q-1): continue
    K=fmpq_mat(mat(q,lambda i,j:s(i+j+1))); W=fmpq_mat(mat(q,lambda i,j:1+nu(i+j+1)))
    one=fmpq_mat(q,1,[1]*q); e=fmpq_mat(q,1,[0]*(q-1)+[1])
    x=K.solve(one); y=K.solve(e); v=W.solve(one); w=W.solve(e)
    ph=sum(x[i,0] for i in range(q)); be=y[q-1,0]*0+sum(y[i,0] for i in range(q)); de=y[q-1,0]
    Wd=w[q-1,0]; G=v[q-1,0]
    X=ph*Wd/c+ph*de-be*be
    print(q,'phi',float(ph),'Wd',float(Wd),'delta',float(de),'X',float(X), 'phi*de-be^2',float(ph*de-be*be),'G',G)
