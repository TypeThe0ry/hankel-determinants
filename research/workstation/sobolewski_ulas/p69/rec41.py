from fractions import Fraction as Fr
import sys
N=int(sys.argv[1])
g=lambda x:(x*x+1)/(x*x+4*x-2)
X={1:Fr(1)}  # x_1: delta_1=d(0)=1? for a=1: d(0)=c(1)-c(0)=1 ; tau_1=1 -> x=1
# q=0 cases: x_2 = -1/3 (rho=2), x_3 = g(x_1)
X[2]=Fr(-1,3); X[3]=g(X[1])
Q=N//4+3
for q in range(4,Q+1):
    m,r=divmod(q,4)
    X[q]=[X[m]/4,g(X[m]),Fr(-1,3),g(X[m+1]) if m+1<=Q and (m+1) in X else None][r]
th={1:Fr(0)}
# need theta_2, theta_3 directly (q=0): inc rho=2: x/(2x+1) with x=x_0=inf -> 1/2 ; rho=3: y/(2y+1), y=x_1=1 -> 1/3
th[2]=Fr(1,2); th[3]=Fr(1,3)
for n in range(4,N+1):
    q,r=divmod(n,4); n0=-(-n//4); x=X[q]; y=X.get(q+1)
    inc=-(2*x+1)/((x-2)*(x*x+2*x+2)) if r<2 else (x/(2*x+1) if r==2 else y/(2*y+1))
    th[n]=th[n0]+inc
print('x range',float(min(X.values())),float(max(X.values())))
neg=[n for n in th if th[n]<0]; print('neg count',len(neg))
print('zeros',[n for n in th if th[n]==0])
print('min |theta| n>=2',min((abs(float(th[n])),n) for n in th if n>=2))
import math
print([ (n,float(th[n])) for n in sorted(th,key=lambda n:abs(th[n]))[:12]])
def v(p,x):
    if x==0: return 99
    n,dn=x.numerator,x.denominator;k=0
    while n%p==0:n//=p;k+=1
    while dn%p==0:dn//=p;k-=1
    return k
from collections import Counter
for p in (2,3,5,7):
    C=Counter(v(p,th[n]) for n in th if n>=2); print(p,sorted(C.items())[:12])
# residue of theta mod 3 when v3=0? 
for p in (2,3):
    C=Counter((v(p,th[n]), (th[n].numerator*pow(th[n].denominator,-1,p**3))%(p**3) if v(p,th[n])==0 else None) for n in th if n>=2); print(p,sorted(C.items(),key=str)[:20])
