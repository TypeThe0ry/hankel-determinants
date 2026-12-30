# Lemma 4.3 in base b (3 -> b, c=b-1), exactly with signs:
#  T^{(k)}_n = c^{n-1} G^{(k)}_{n-1};  gamma^{(k)}_n = c^{n-1}(c D^{(k)}_n - b S^{(k)}_n);
#  Phi^{(m)}_q = D^{(m-1)}_q T^{(m)}_{q+1} + c D^{(m-1)}_{q+1} T^{(m)}_q = c^q G^{(m-1)}_q D^{(m)}_q.
import flint, sys
from collections import Counter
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
def bord(n,f): return int(flint.fmpz_mat(n+1,n+1,[(f(i,j) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det())
C=Counter()
for k in range(0,K):
  W=lambda i,j:w(i+j+k+1); H=lambda i,j:sb(i+j+k)
  for n in range(1,N):
    C['T',adj1(n,H)==c**(n-1)*bord(n-1,W)]+=1
    C['gamma',bord(n,H)==c**(n-1)*(c*det(n,W)-b*adj1(n,W))]+=1
for m in range(1,K):
  Wp=lambda i,j:w(i+j+m); W=lambda i,j:w(i+j+m+1); H=lambda i,j:sb(i+j+m)
  for q in range(0,N-1):
    Phi=det(q,Wp)*adj1(q+1,H)+c*det(q+1,Wp)*adj1(q,H)
    C['Phi',Phi==c**q*bord(q,Wp)*det(q,W)]+=1
print('b',b,dict(C))
