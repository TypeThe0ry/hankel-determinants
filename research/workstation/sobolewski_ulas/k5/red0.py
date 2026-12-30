# verify last-digit reduction of H^(k)_{bq}, k<b
import sys
from flint import fmpz_mat, fmpq_mat, fmpq
b=int(sys.argv[1]); c=b-1
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def nu(m):
    k=0
    while m%b==0: m//=b;k+=1
    return k
def mat(n,f): return fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
def blk(B):  # B: b x b list of q x q fmpz_mat -> big
    q=B[0][0].nrows(); n=b*q
    return fmpz_mat(n,n,[B[i//q][j//q][i%q,j%q] for i in range(n) for j in range(n)])
for k in range(1,b):
  for q in range(1,9):
    H=mat(b*q,lambda i,j:s(i+j+k)); dH=H.det()
    Z=mat(q,lambda i,j:0); J=mat(q,lambda i,j:1)
    H0=mat(q,lambda i,j:s(i+j)); W0=mat(q,lambda i,j:1+nu(i+j+1)); W1=mat(q,lambda i,j:1+nu(i+j+2))
    B=[[Z]*b for _ in range(b)]
    B[0][0]=H0+k*J
    for u in range(1,b): B[0][u]=J-(c*W0 if u==b-k else Z)
    for r in range(1,b): B[r][0]=J-(c*W0 if r==b-k else Z)
    for r in range(1,b):
      for u in range(1,b):
        t=r+u; X=Z
        if t==b-k: X=X-c*W0
        if t==b-k+1: X=X+c*W0
        if t==2*b-k: X=X-c*W1
        if t==2*b-k+1: X=X+c*W1
        B[r][u]=X
    dM=blk(B).det()
    assert abs(dM)==abs(dH),(k,q,dM,dH)
print('reduction ok b=%d'%b)
