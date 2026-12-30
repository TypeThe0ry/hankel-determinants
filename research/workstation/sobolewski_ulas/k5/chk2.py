# verify: at N=bq+2 (M=bq+1) and N=bq+b-2 (M=bq+b-1), q in D, q>=1:
# m_N = -a(4DPa k^2 - 4Da k lam + 2D k lam^2 - 2P k lam^2 + a lam^2)/(DP)
# with P=phi_M, D=phi_M-phi_{M'}, M'=bq resp. b(q+1), k=psi_{M'}/phi_{M'}, lam=k P-psi_M, a=psi'_N, psi_N=-a, phi_N=0
# and lam*theta_M = alpha_q(1+ups) resp alpha_{q+1}+alpha_q ups  (checked indirectly: L>=c)
from flint import fmpq_mat
import sys
def run(b,Nmax):
    c=b-1
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    def gram(N):
        g=fmpq_mat(N,N,[s(i+j+1) for i in range(N) for j in range(N)]).inv()
        one=[sum(g[i,j] for j in range(N)) for i in range(N)]
        return sum(one), one[0], one[1], g[0,0]*g[1,1]-g[0,1]**2
    cnt=0
    for q in range(1,300):
        if not inD(q): continue
        for (N,M,Mp) in ((b*q+2,b*q+1,b*q),(b*q+b-2,b*q+b-1,b*q+b)):
            if Mp>Nmax: continue
            f0,p0,_,_=gram(Mp); k=p0/f0
            P,psM,_,_=gram(M)
            fN,psN,a,mN=gram(N)
            D=P-f0; lam=k*P-psM
            assert fN==0 and psN==-a and D<0 and lam>0 and a>0
            F=-a*(4*D*P*a*k**2-4*D*a*k*lam+2*D*k*lam**2-2*P*k*lam**2+a*lam**2)/(D*P)
            assert F==mN and mN>0, (b,q,N)
            assert lam/(k*P)>=c
            cnt+=1
    print('b=%d: formula and sign verified at %d orders'%(b,cnt)); sys.stdout.flush()
for b in (5,6,7,8,9,10): run(b,320)
