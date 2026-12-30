from fractions import Fraction as F
import sys
N=int(sys.argv[1])
phi=lambda x:(x*x+1)/(x*x+4*x-2)
u=lambda x:-(2*x+1)/((x-2)*(x*x+2*x+2)); v=lambda x:x/(2*x+1)
X={1:F(1)}
Q=N//4+3
X[2]=F(-1,3); X[3]=phi(X[1])  # q=0: x_2=-1/3, x_3=phi(x_1)
for q in range(4,Q):
    m,r=divmod(q,4); X[q]=[X[m]/4,phi(X[m]),F(-1,3),phi(X[m+1])][r]
T={1:F(0)}
# q=0 increments: n=2 (rho=2,q=0): need direct; n=3 rho=3 q=0: v(x_1)
def b4(n):
    s=''
    while n: s=str(n%4)+s; n//=4
    return s
import itertools
for n in range(2,N+1):
    q,r=divmod(n,4); n0=-(-n//4)
    if q==0:
        inc={2:None,3:v(X[1])}[r]
        if inc is None: inc=T.get('n2')
    else:
        inc=[u(X[q]),u(X[q]),v(X[q]),v(X[q+1])][r]
    T[n]=T[n0]+inc if inc is not None else None
    if T[n] is None: print('n',n,'needs direct'); break
