# zero pattern of delta_q, tau_q (mod two primes) for digit count
import sys
from flint import nmod_mat
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
d=[c(m+1)-c(m) for m in range(2*N+2)]
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
P=2**61-1
out=[]
for q in range(1,N+1):
    D=nmod_mat(q,q,[d[i+j] for i in range(q) for j in range(q)],P); dl=int(D.det())
    B=nmod_mat(q+1,q+1,[(d[i+j] if i<q and j<q else (0 if i==q and j==q else 1)) for i in range(q+1) for j in range(q+1)],P); t=int(B.det())
    out.append('%s:%s%s'%(rep(q),'d' if dl==0 else '','t' if t==0 else ''))
print(' '.join(out))
