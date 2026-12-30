from flint import fmpz_mat, fmpq_mat, fmpq
import sys
def seq(N):
    r={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}
    w=[1]
    while len(w)<N:
        nw=[]
        for c in w: nw+=r[c]
        w=nw
    return w[:N]
def hank(a,n,k): return fmpz_mat(n,n,[a[k+i+j] for i in range(n) for j in range(n)])
def HS(a,n,k):
    M=hank(a,n,k); H=M.det()
    if H==0:
        # S via det(M+J)-H
        return H, fmpz_mat(n,n,[a[k+i+j]+1 for i in range(n) for j in range(n)]).det()-H
    return H, fmpz_mat(n,n,[a[k+i+j]+1 for i in range(n) for j in range(n)]).det()-H
if __name__=="__main__":
    a=seq(5000)
    v=[3,4,5,6]; b=[v[c-1] for c in a]
    print(HS(b,11,189))
    print(HS([v2 for v2 in a],11,189))
