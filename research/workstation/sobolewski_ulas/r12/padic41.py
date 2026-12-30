import sys
from fractions import Fraction as Fr
N=int(sys.argv[1]); Q=N//4+3
phi=lambda x:(x*x+1)/(x*x+4*x-2)
X={1:Fr(1),2:Fr(-1,3),3:phi(Fr(1))}
for q in range(4,Q+1):
    m,r=divmod(q,4)
    X[q]= X[m]/4 if r==0 else phi(X[m]) if r==1 else Fr(-1,3) if r==2 else phi(X[m+1])
F=lambda x:-(2*x+1)/((x-2)*(x*x+2*x+2)); G=lambda x:x/(2*x+1)
th={1:Fr(0),2:Fr(1,2),3:Fr(1,3)}
for n in range(4,N+1):
    q,r=divmod(n,4); n0=-(-n//4)
    th[n]=th[n0]+(F(X[q]) if r<2 else G(X[q]) if r==2 else G(X[q+1]))
def v(x,p):
    if x==0: return 10**9
    a,b=x.numerator,x.denominator; k=0
    while a%p==0: a//=p;k+=1
    while b%p==0: b//=p;k-=1
    return k
for p in [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]:
    vs=[v(th[n],p) for n in range(2,N+1)]
    vx=[v(X[q],p) for q in range(1,Q)]
    print(p,'theta v max',max(vs),'#v>0',sum(1 for t in vs if t>0),' x v range',min(vx),max(vx))
