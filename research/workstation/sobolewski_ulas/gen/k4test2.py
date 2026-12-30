from flint import fmpq_mat
from fractions import Fraction as Fr
import sys
F=lambda x: Fr(int(x.p),int(x.q)); sg=lambda v:(v>0)-(v<0)
b=int(sys.argv[1]); NM=int(sys.argv[2])
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
for N in range(2,NM+1):
    M=fmpq_mat(N,N,[s(i+j) for i in range(N) for j in range(N)])
    if M.det()==0: continue
    I=M.inv(); a,bb,c=F(I[0,0]),F(I[0,1]),F(I[1,1]); m2=a*c-bb*bb
    u=M.solve(fmpq_mat(N,1,[1]*N)); phi=sum(F(u[i,0]) for i in range(N)); p0=F(u[0,0]); p1=F(u[1,0])
    d3=phi*m2-p0*(p0*c-p1*bb)+p1*(p0*bb-p1*a)
    print(N,N%b,'I00=%s I01=%s I11=%s minor=%s | phi=%s psi0=%s psi1=%s | phi*I00-psi0^2=%s phi*I11-psi1^2=%s det3=%s'%(a,bb,c,m2,phi,p0,p1,phi*a-p0*p0,phi*c-p1*p1,d3))
