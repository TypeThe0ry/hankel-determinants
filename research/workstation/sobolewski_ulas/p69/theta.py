import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dt(q,f):
    if q==0: return (1,0)
    M=fmpz_mat(q,q,[f(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D, int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
HS=[dt(n,c) for n in range(N+1)]
DT=[dt(q,d) for q in range(N//b+3)]
th={n:Fr(*HS[n]) for n in range(1,N+1) if HS[n][1]!=0}
print('S=0 at',[n for n in range(1,N+1) if HS[n][1]==0])
print('theta<0:',[n for n in th if th[n]<0][:30]); print('theta=0:',[n for n in th if th[n]==0])
print('tau=0 at q:',[q for q in range(1,len(DT)) if DT[q][1]==0], ' delta=0 at',[q for q in range(1,len(DT)) if DT[q][0]==0])
xs=[Fr(*DT[q]) for q in range(1,len(DT)) if DT[q][1]]
print('x range',float(min(xs)),float(max(xs)), 'distinct',len(set(xs)), sorted(set(float(v) for v in xs))[:20])
