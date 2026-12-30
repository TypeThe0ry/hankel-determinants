# compare recursions (from symbolic reduction) with direct exact determinants, b=4,a=2
from fractions import Fraction as Fr
from flint import fmpz_mat
b,a=4,2
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dS(n,f):
    if n==0: return 1,0
    M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det()); return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
N=260; Q=N//4+2
f=lambda x:(2*x-1)/(x*x+6)
X={1:Fr(0),2:Fr(1,3),3:f(Fr(0))}
for q in range(4,Q+1):
    m,r=divmod(q,4)
    X[q]={0:X[m]/4,1:f(X[m]),2:Fr(1,3),3:f(X[m+1]) if m+1 in X else None}[r]
th={1:Fr(0),2:Fr(0),3:Fr(1,3)}
for n in range(4,N+1):
    q,r=divmod(n,4); n0=-(-n//4)
    x=X[q]; y=X.get(q+1)
    inc=(1+x-x*x)/((x+2)*(x*x-2*x+2)) if r<2 else (1/(3-x) if r==2 else 1/(3-y))
    th[n]=th[n0]+inc
bad=0
for q in range(1,Q+1):
    D,T=dS(q,d)
    if T==0 or Fr(D,T)!=X[q]: bad+=1; print('x bad',q)
for n in range(1,N+1,7):
    D,S=dS(n,c)
    if S==0 or Fr(D,S)!=th[n]: bad+=1; print('theta bad',n)
I=[x for x in X.values()]
print('bad',bad,'x range',float(min(I)),float(max(I)),'min theta n>=3',float(min(th[n] for n in th if n>=3)))
