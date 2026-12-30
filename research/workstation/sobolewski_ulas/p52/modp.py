import sys
from flint import nmod_mat
N=int(sys.argv[1])
for b,a in [(4,1),(5,2),(4,2),(5,1)]:
    def c(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    seq=[c(m) for m in range(2*N)]
    for p in (2,3,5,7):
        Z=[n for n in range(1,N+1) if nmod_mat(n,n,[seq[i+j] for i in range(n) for j in range(n)],p).det()==0]
        print(b,a,'p',p,len(Z),Z[:25],flush=True)
