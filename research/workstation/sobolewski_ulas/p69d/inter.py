import sys
from flint import nmod_mat
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
seq=[c(m) for m in range(2*N)]
S=None
for p in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
    Z=set(n for n in range(1,N+1) if nmod_mat(n,n,[seq[i+j] for i in range(n) for j in range(n)],p).det()==0)
    S=Z if S is None else S&Z
    print(p,len(Z),'intersection',len(S),sorted(S)[:12],flush=True)
