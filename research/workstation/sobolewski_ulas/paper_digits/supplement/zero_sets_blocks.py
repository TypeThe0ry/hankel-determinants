# Zero sets of det[e(i+j)]_{i,j<n}, e(m) = number of occurrences of a block of digits in the base-b expansion of m (determinants modulo two primes).  Usage: python zero_sets_blocks.py b N block1 block2 ...
import sys
from flint import nmod_mat
P1,P2=2**61-1,1000000007
def cnt(m,blk,b):
    s=''
    while m: s=str(m%b)+s; m//=b
    return sum(1 for i in range(len(s)-len(blk)+1) if s[i:i+len(blk)]==blk)
def zs(blk,b,N):
    seq=[cnt(m,blk,b) for m in range(2*N)]
    Z=[]
    for n in range(1,N+1):
        e=[seq[i+j] for i in range(n) for j in range(n)]
        if nmod_mat(n,n,e,P1).det()==0 and nmod_mat(n,n,e,P2).det()==0: Z.append(n)
    return Z
if __name__=="__main__":
 b=int(sys.argv[1]); N=int(sys.argv[2])
 for blk in sys.argv[3:]:
    Z=zs(blk,b,N); print(b,blk,len(Z),Z[:30],flush=True)
