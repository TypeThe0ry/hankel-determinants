# Theorem 1.1 of the note: for the count c_a of the digit a in base b, d(m)=c_a(m+1)-c_a(m), Delta_q=[d(i+j)]_{q x q},
# delta_q=det Delta_q, tau_q=1^T adj(Delta_q) 1:
#    det(Delta_{bq}+cU) = eps*(delta_q + b c tau_q) * F(delta_q,tau_q),  F(x,y)=prod_{zeta^b=1, zeta!=1} (x+zeta^a(1-zeta) y).
# with the sign (-1)^(q*floor(b/2)).  Exact integer arithmetic; the identity is checked through its constant term and
# its coefficient of c.
import sys
from flint import fmpz_mat
import sympy as sp
def run(b,a,QMAX):
    def c(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    def dt(q):
        if q==0: return (1,0)
        M=fmpz_mat(q,q,[c(i+j+1)-c(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
        return D,int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
    x,y,z=sp.symbols('x y z')
    F=sp.Poly(sp.resultant(sum(z**i for i in range(b)), x+z**a*(1-z)*y, z),x,y)
    F=F*sp.Poly(1/F.LC(),x,y)  # the product is monic in x
    Fl=sp.lambdify((x,y),F.as_expr())
    bad=[]
    for q in range(1,QMAX+1):
        de,ta=dt(q); D,T=dt(b*q); f=int(Fl(de,ta))
        e=(-1)**(q*(b//2))
        if (D,T)!=(e*de*f,e*b*ta*f): bad.append(q)
    print('b=%d a=%d  F=%s  q<=%d  failures: %s'%(b,a,F.as_expr(),QMAX,bad))
if __name__=='__main__':
    for b in range(2,8):
        for a in range(1,b): run(b,a,max(6,60//b))
