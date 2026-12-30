import sys; sys.path.insert(0,'.')
from h import *
from flint import fmpq_mat, fmpz_mat
a=seq(1<<12)
def v2q(q):
    n=abs(int(q.p)); d=int(q.q); c=0
    while n%2==0: n//=2; c+=1
    while d%2==0: d//=2; c-=1
    return c
for j in range(3,9):
    p=2**j
    S=fmpq_mat(fmpz_mat(p,p,[a[p+(r+c)%p] for r in range(p) for c in range(p)]))
    I=S.inv()
    vals=set(v2q(I[r,c]) for r in range(p) for c in range(p))
    print(j,p,'set of v2 over all p^2 entries of S^{-1}:',vals,'predicted',2-2*j)
