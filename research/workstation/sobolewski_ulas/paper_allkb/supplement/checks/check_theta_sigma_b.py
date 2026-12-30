# general b: is theta^{(k)}_n = h/T > 0 whenever T != 0 (k>=1)?  and sigma range of W^{(t)}
import flint, sys
from fractions import Fraction as Fr
b=int(sys.argv[1]); c=b-1; K=int(sys.argv[2]); N=int(sys.argv[3])
def nu(z):
    v=0
    while z%b==0: z//=b; v+=1
    return v
def sb(z):
    r=0
    while z: r+=z%b; z//=b
    return r
w=lambda z:1+nu(z)
def det(n,f): return 1 if n==0 else int(flint.fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)]).det())
def adj1(n,f):
    if n==0: return 0
    return -int(flint.fmpz_mat(n+1,n+1,[(f(i,j) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)]).det())
neg=[]; smax=Fr(0); sbad=[]
for k in range(0,K):
  H=lambda i,j:sb(i+j+k); W=lambda i,j:w(i+j+k+1)
  for n in range(1,N):
    if k>=1:
      T=adj1(n,H)
      if T and Fr(det(n,H),T)<=0: neg.append((k,n))
    D=det(n,W)
    if D:
      s=Fr(adj1(n,W),D)
      if s<0 or s>1: sbad.append((k,n,s))
      if s<1: smax=max(smax,s)
print('b',b,'theta<=0:',neg[:20],len(neg),'sigma out of [0,1]:',sbad[:5],'max sigma<1:',smax)
