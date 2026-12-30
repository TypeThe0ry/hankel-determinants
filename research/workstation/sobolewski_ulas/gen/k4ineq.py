from flint import fmpq_mat
from fractions import Fraction as Fr
import sys
F=lambda x: Fr(int(x.p),int(x.q))
b=int(sys.argv[1]); QM=int(sys.argv[2]); c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
w=lambda m: 1+next(k for k in range(60) if m%(b**(k+1)))
def W(q):
    return fmpq_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)])
def al(q):
    if q==0: return None
    return F(W(q).solve(fmpq_mat(q,1,[1]*q))[0,0])
def aq(q):
    if q==0: return Fr(1)
    M=fmpq_mat(q+1,q+1,[w(i+j+1) if j<q else 1 for i in range(q+1) for j in range(q+1)])  # x^T [W|1] = (0..0,1)
    x=M.transpose().solve(fmpq_mat(q+1,1,[0]*q+[1])); return F(x[0,0])
def inv0(N):
    M=fmpq_mat(N,N,[s(i+j) for i in range(N) for j in range(N)]); I=M.inv()
    u=M.solve(fmpq_mat(N,1,[1]*N)); return I,sum(F(u[i,0]) for i in range(N)),F(u[0,0]),F(u[1,0])
ok=True
for q in range(1,QM+1):
    if not inD(q): continue
    p=aq(q)
    for M,Np,star in ((b*q+1,b*q+2,q),(b*(q+1),b*q+b-1,q+1)):
        if Np==b*q+2 and b==3: continue
        I,phi,p0,p1=inv0(M); eta=1/phi; mu=p0/phi; xi=F(I[0,0])-p0*p0/phi; kap=al(star)/c
        I2,phi2,q0,q1=inv0(Np); minor=F(I2[0,0])*F(I2[1,1])-F(I2[0,1])**2
        pred=p*(xi*(2*kap-p*eta)-p*(mu+kap)**2)
        assert phi2==0 and q0==-p and q1==p, (q,M)
        A=-xi*(p*eta-2*kap); B=p*(mu+kap)**2
        ok&=(pred==minor)
        print('q=%d M=%d N\'=%d: formula %s minor>0 %s | eta=%.4f mu=%.4f xi=%.4f kappa=%.4f p=%.3f | A/B=%.3f'%(q,M,Np,pred==minor,minor>0,eta,mu,xi,kap,p,float(A/B) if B else 9e9))
print('all formula ok',ok)
