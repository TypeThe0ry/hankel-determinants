import flint, sys
from collections import Counter
b=int(sys.argv[1]); c=b-1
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
for k in range(1,int(sys.argv[2])):
  W=lambda i,j:w(i+j+k+1); H=lambda i,j:sb(i+j+k)
  for n in range(1,int(sys.argv[3])):
    T=adj1(n,H); G=bord(n-1,W) if n>1 else 1
    ga=bord(n,H); D=det(n,W); S=adj1(n,W)
    r1 = abs(T)==abs(c**(n-1)*G)
    r2 = abs(ga)==abs(c**(n-1)*(c*D-b*S))
    r2b= abs(ga)==abs(c**(n-1)*(c*D-3*S))
    C[(r1,r2,r2b)]+=1
print(b,C)
