from fractions import Fraction as F
import random
phi=lambda x:(x*x+1)/(x*x+4*x-2)
u=lambda x:-(2*x+1)/((x-2)*(x*x+2*x+2)); v=lambda x:x/(2*x+1)
X={1:F(1),2:F(-1,3)}; X[3]=phi(X[1])
def gx(q):
    if q in X: return X[q]
    m,r=divmod(q,4); X[q]=[gx(m)/4,phi(gx(m)),F(-1,3),phi(gx(m+1))][r]; return X[q]
def incs(n):
    L=[]
    while n>3:
        q,r=divmod(n,4); L.append([u(gx(q)),u(gx(q)),v(gx(q)),v(gx(q+1))][r]); n=-(-n//4)
    L.append({1:F(0),2:F(1,2),3:F(1,3)}[n]); return L
def val(x,p):
    if x==0: return 10**9
    a,b,k=x.numerator,x.denominator,0
    while a%p==0: a//=p;k+=1
    while b%p==0: b//=p;k-=1
    return k
random.seed(1)
for p in (2,3,5,7,11,13):
    ok=0;tot=0
    for n in random.sample(range(4,10**6),3000):
        L=[t for t in incs(n) if t!=0]; vs=sorted(val(t,p) for t in L)
        tot+=1; ok+= (len(vs)==1 or vs[0]<vs[1])
    print(p,ok,tot)
