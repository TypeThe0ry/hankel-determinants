import sys
from flint import fmpq_mat
from fractions import Fraction as Fr
b=int(sys.argv[1]); qs=[int(x) for x in sys.argv[2:]]
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
F=lambda x: Fr(int(x.p),int(x.q))
for q in qs:
    for n in (b*q-1,b*q,b*q+1,b*q+2):
        M=fmpq_mat(n,n,[s(i+j+2) for i in range(n) for j in range(n)])
        if M.det()==0: print(n,'singular'); continue
        one=fmpq_mat(n,1,[1]*n); u=M.solve(one); e0=fmpq_mat(n,1,[1]+[0]*(n-1)); x=M.solve(e0)
        phi=sum(F(u[i,0]) for i in range(n)); psi=F(u[0,0]); chi=F(x[0,0])
        print('b=%d q=%d n=%d: phi=%s psi=%s chi=%s (%.5f)'%(b,q,n,phi,psi,chi,float(chi)))
