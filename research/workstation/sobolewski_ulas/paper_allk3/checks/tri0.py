# Check Lemma (levels 3j) for j=0..4 incl. j=0, exact; and theta^{(0)}_n>0 for n>=2 when T!=0.
import flint
from fractions import Fraction as Fr
def nu3(z):
    v=0
    while z%3==0: z//=3; v+=1
    return v
def s3(z):
    r=0
    while z: r+=z%3; z//=3
    return r
w=lambda z:1+nu3(z); c=2
def det(n,f): return 1 if n==0 else int(flint.fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)]).det())
def adj1(n,f):
    if n==0: return 0
    return -int(flint.fmpz_mat(n+1,n+1,[(f(i,j) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)]).det())
def bord(n,f): return int(flint.fmpz_mat(n+1,n+1,[(f(i,j) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det())
bad=0; cnt=0
for j in range(0,5):
  W=lambda i,k:w(i+k+j+1); H=lambda i,k:s3(i+k+j); HK=lambda i,k:s3(i+k+3*j)
  for u in range(0,14):
    D,S=det(u,W),adj1(u,W)
    for rho,n0 in ((0,u),(1,u+1)):
      n=3*u+rho
      if n==0: continue
      eps=(-1)**u
      hn,Tn=det(n,HK),adj1(n,HK)
      ok = Tn==eps*c**(2*u)*D*D*adj1(n0,H) and 2*hn==eps*c**(2*u)*(2*D*D*det(n0,H)+3*D*S*adj1(n0,H))
      cnt+=1; bad+= not ok
    n=3*u+2; hn,Tn=det(n,HK),adj1(n,HK); G=bord(u,W)
    ok = Tn==0 and abs(hn)==c**(2*u)*abs(adj1(u+1,H))*G*G
    cnt+=1; bad+= not ok
print('tri j=0..4:',cnt,'bad',bad)
H0=lambda i,k:s3(i+k); neg=0
for n in range(2,60):
  T=adj1(n,H0)
  if T and Fr(det(n,H0),T)<=0: neg+=1
print('theta0<=0 for 2<=n<60:',neg)
