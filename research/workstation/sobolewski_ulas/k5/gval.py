import sys
from flint import fmpz_mat, fmpq
b=int(sys.argv[1])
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
for q in range(1,int(sys.argv[2])):
    if not(inD(q) or inD(q-1)): continue
    W1=mat(q,lambda i,j:1+nu(i+j+2)); W0=mat(q,lambda i,j:1+nu(i+j+1))
    x1=W1.solve(fmpz_mat(q,1,[1]*q)); x0=W0.solve(fmpz_mat(q,1,[1]*q))
    print(q, 'D' if inD(q) else 'D+1', 'g1=',x1[q-1,0],'g0=',x0[q-1,0], 'sig1=',sum(x1[i,0] for i in range(q)),'sig0=',sum(x0[i,0] for i in range(q)))
