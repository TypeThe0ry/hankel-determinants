from flint import fmpz_mat, fmpq
from fractions import Fraction as Fr
b=4;a=1;N=70
def c(m):
    t=0
    while m>0: t+=(m%b==a); m//=b
    return t
C=[c(m) for m in range(2*N+3)]
def val(x,p):
    if x==0: return 'inf'
    v=0;n,d=x.numerator,x.denominator
    while n%p==0: n//=p; v+=1
    while d%p==0: d//=p; v-=1
    return v
def res(x,p):
    v=val(x,p)
    if v=='inf': return 0
    y=x/Fr(p)**v
    return (y.numerator*pow(y.denominator,-1,p))%p
for n in range(2,N+1):
    M=fmpz_mat(n,n,[C[i+j] for i in range(n) for j in range(n)])
    H=int(M.det())
    M1=fmpz_mat(n+1,n+1,[ (C[i+j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    S=-int(M1.det())
    th=Fr(H,S) if S else None
    print(n, n%4, 'theta',th, 'v2',val(th,2),'v3',val(th,3),'r3',res(th,3),'v5',val(th,5), 'sign', (th>0)-(th<0))
