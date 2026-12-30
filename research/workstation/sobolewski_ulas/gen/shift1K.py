# test: for n=bq+rho, rho in {1,b-1}: h_n = +- c^{(b-2)p} D_p^{b-2} det K(kappa),  p=q (rho=1) or q+1 (rho=b-1), kappa=-(b-2)sigma_p/2,
# K(k)=[[Sigma_{q+1}+(1-k)U, cU-cR],[cU-cR^T, cW_q]], R=W_{(q+1)xq}, c=b-1.  Also Jacobi-type: gamma_q^2 = h_q T_{q+1} - h_{q+1} T_q ?
import sys
from flint import fmpz_mat, fmpq_mat, fmpq
b=int(sys.argv[1]); QS=[int(x) for x in sys.argv[2].split(',')]; c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    k=1
    while m%b==0: m//=b;k+=1
    return k
def dS(n,f):
    if n<=0: return (1,0)
    M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
    return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
for q in QS:
    for rho in (1,b-1):
        n=b*q+rho; p=q if rho==1 else q+1
        Dp,Sp=dS(p,lambda x:w(x+1))
        if Dp==0: continue
        kap=fmpq(-(b-2)*Sp,2*Dp)
        N=2*q+1; K=fmpq_mat(N,N)
        for i in range(q+1):
            for j in range(q+1): K[i,j]=fmpq(s(i+j)+1)-kap
            for j in range(q): K[i,q+1+j]=c-c*w(i+j+1); K[q+1+j,i]=c-c*w(i+j+1)
        for i in range(q):
            for j in range(q): K[q+1+i,q+1+j]=c*w(i+j+1)
        pred=fmpq(c**((b-2)*p)*Dp**(b-2))*K.det(); h=dS(n,lambda x:s(x+1))[0]
        print('q=%d rho=%d n=%d ok=%s'%(q,rho,n, pred==h or pred==-h))
    hq,Tq=dS(q,lambda x:s(x+1)); h1,T1=dS(q+1,lambda x:s(x+1))
    gam=int(fmpz_mat(q+1,q+1,[(s(i+j+1) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
    print('   gamma^2 =',gam*gam,' hq*T1-h1*Tq =',hq*T1-h1*Tq)
