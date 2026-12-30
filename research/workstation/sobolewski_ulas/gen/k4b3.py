from flint import fmpq_mat
from fractions import Fraction as Fr
F=lambda x: Fr(int(x.p),int(x.q)); b=3; c=2
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    k=1
    while m%b==0: m//=b; k+=1
    return k
def inD(n):
    if n<0: return False
    while n:
        if n%b==1: return False
        n//=b
    return True
for N in range(3,125):
    if not any(inD(N-t) for t in (0,1,2)): continue
    M=fmpq_mat(N,N,[s(i+j) for i in range(N) for j in range(N)]); I=M.inv(); u=M.solve(fmpq_mat(N,1,[1]*N))
    phi=sum(F(u[i,0]) for i in range(N)); psi=F(u[0,0]); chi=F(I[0,0]); m=chi*F(I[1,1])-F(I[0,1])**2
    q,r=divmod(N,3)
    if r<2:
        W=fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)]); Wi=W.inv()
        al=sum(F(Wi[0,j]) for j in range(q)); be=F(Wi[0,0]); kap=al/c
        t1=kap*kap*(phi*chi-psi*psi); t2=chi*be/2
        print('N=%d=3*%d+%d formula %s | q%%3=%d beta=%.4f | t1=%.5f t2=%.5f m=%.5f  phi=%s'%(N,q,r,m==t1+t2,q%3,be,t1,t2,m,phi))
    else:
        print('N=%d (=2 mod 3) m=%.5f phi=%s psi=%s'%(N,m,phi,psi))
