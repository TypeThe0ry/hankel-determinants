import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b=int(sys.argv[1]); QM=int(sys.argv[2]); c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    k=1
    while m%b==0: m//=b;k+=1
    return k
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
def dS(n,f):
    if n<=0: return (1,0)
    M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
    return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
def bord(q,f):
    if q==0: return 1
    return int(fmpz_mat(q+1,q+1,[(f(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
for q in range(0,QM+1):
    if not (inD(q) or inD(q-1)): continue
    hq,Tq=dS(q,lambda x:s(x+1)); h1,T1=dS(q+1,lambda x:s(x+1)); Dq,Sq=dS(q,lambda x:w(x+1)); D1,S1=dS(q+1,lambda x:w(x+1))
    G=bord(q,lambda x:w(x+1)); gam=bord(q,lambda x:s(x+1))
    sig=Fr(Sq,Dq); g=Fr(G,Dq); de=Fr(D1,Dq)
    out=[]
    for rho,p in ((1,q),(b-1,q+1)):
        Dp,Sp=(Dq,Sq) if p==q else (D1,S1)
        if Dp==0: out.append('rho=%d: D_p=0'%rho); continue
        tau=1+Fr((b-2)*Sp,2*Dp)+(b-2)-c*sig
        S=h1+tau*T1+c*de*(hq+tau*Tq)-2*c*g*gam-c*c*g*g*Tq
        n=b*q+rho; h=dS(n,lambda x:s(x+1))[0]
        pred=c**((b-2)*p+q)*Dp**(b-2)*Dq*S
        out.append('rho=%d ok=%s h!=0:%s'%(rho,pred==h or pred==-h,h!=0))
    extra=''
    if inD(q) and q>=1 and Tq and T1:
        th=Fr(hq,Tq); th1=Fr(h1,T1); sg1=Fr(S1,D1)
        extra=' | T_q*T_q1>0:%s th=%s th1=%s sig=%s sig1=%s sign(g*gam*Tq)=%d'%(Tq*T1>0,th,th1,sig,sg1,(g*gam*Tq>0)-(g*gam*Tq<0))
    print(q,inD(q),' ; '.join(out),extra)
