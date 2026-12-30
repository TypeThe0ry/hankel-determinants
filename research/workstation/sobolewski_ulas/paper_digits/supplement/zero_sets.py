# Zero sets of det[c(i+j)]_{i,j<n} for the count c of the digit a in base b (determinants modulo two primes; a zero modulo both is reported).  Usage: python zero_sets.py b N
import sys
from flint import nmod_mat
P1,P2=2**61-1,1000000007
def zeroset(b,a,N):
    def c(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    seq=[c(m) for m in range(2*N)]
    Z=[]
    for n in range(1,N+1):
        e=[seq[i+j] for i in range(n) for j in range(n)]
        if nmod_mat(n,n,e,P1).det()==0 and nmod_mat(n,n,e,P2).det()==0: Z.append(n)
    return Z
if __name__=="__main__":
  b,N=int(sys.argv[1]),int(sys.argv[2])
  for a in range(1,b):
      Z=zeroset(b,a,N); print(b,a,len(Z),Z[:40],flush=True)
