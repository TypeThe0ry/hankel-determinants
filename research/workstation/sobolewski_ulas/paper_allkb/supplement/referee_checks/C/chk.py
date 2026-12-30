import flint, sys
from fractions import Fraction as Fr
from functools import lru_cache
b=int(sys.argv[1]); MMAX=int(sys.argv[2]); QMAX=int(sys.argv[3])
c=b-1
def nu(m):
    v=0
    while m%b==0: m//=b; v+=1
    return v
def w(m): return 1+nu(m)
def sb(m):
    s=0
    while m: s+=m%b; m//=b
    return s
def det(rows):
    n=len(rows)
    if n==0: return 1
    return int(flint.fmpz_mat(n,n,[x for r in rows for x in r]).det())
def bord(rows):  # 1^T adj 1 = -det[[A,1],[1,0]]
    n=len(rows)
    if n==0: return 0
    R=[r+[1] for r in rows]+[[1]*n+[0]]
    return -det(R)
@lru_cache(None)
def Wm(t,n): return [[w(i+j+t+1) for j in range(n)] for i in range(n)]
@lru_cache(None)
def D(t,n): return det(Wm(t,n))
@lru_cache(None)
def S(t,n): return bord(Wm(t,n))
@lru_cache(None)
def G(t,n): return det([[w(i+j+t+1) for j in range(n)]+[1] for i in range(n+1)])
@lru_cache(None)
def h(k,n): return det([[sb(i+j+k) for j in range(n)] for i in range(n)])
@lru_cache(None)
def T(k,n): return bord([[sb(i+j+k) for j in range(n)] for i in range(n)])
@lru_cache(None)
def gam(k,n): return det([[sb(i+j+k) for j in range(n)]+[1] for i in range(n+1)])
bad=0; cnt=0; case2=0; amax=0; minmargin=None
for m in range(1,MMAX+1):
  for q in range(0,QMAX+1):
    d,e,Gq=D(m-1,q),D(m-1,q+1),G(m-1,q)
    h0,h1,T0,T1,g=h(m,q),h(m,q+1),T(m,q),T(m,q+1),gam(m,q)
    Dp,Sp=D(m,q),S(m,q)
    Phi=d*T1+c*e*T0
    assert Phi==c**q*Gq*Dp
    assert S(m-1,q)*T1+c*S(m-1,q+1)*T0==c**q*Gq*Sp
    for mu in range(1,b):
      tau=b-mu
      for ip in (0,1):
        sig=lambda t,n: Fr(S(t,n),D(t,n))
        if Dp==0 or D(m-1,q+ip)==0: continue
        vs=sig(m,q); si=sig(m-1,q+ip)
        x=tau+Fr(tau*(tau-1),2*c)*vs+Fr(mu*(mu-1),2*c)*si
        P=d*h1+c*e*h0+((x+2*mu-b)*d-Fr(mu*mu,c)*S(m-1,q))*T1+c*((x+2*mu-b)*e-Fr(mu*mu,c)*S(m-1,q+1))*T0-2*mu*Gq*g
        kap=Fr(mu*(2*b-mu),c)
        assert P==d*h1+c*e*h0+c**q*Gq*((x-b)*Dp+kap*Sp)
        if Phi!=0:
          cnt+=1
          s0,s1=sig(m-1,q),sig(m-1,q+1)
          for i,(Ti,hi,si_) in enumerate([(T0,h0,s0),(T1,h1,s1)]):
            if Ti!=0:
              assert P/Phi==x-b+kap*vs+Fr(hi,Ti)+c*(1-Fr(b,c)*vs)**2/(si_-vs)
          r=P/Phi
          if r<=0: bad+=1; print("NEG",m,q,mu,ip,r)
          # case
          c1=any(Ti!=0 and si_>vs for Ti,si_ in [(T0,s0),(T1,s1)])
          if not c1:
            case2+=1
            a=0;mm,qq=m,q
            while mm%b==0 and qq%b==0: mm//=b;qq//=b;a+=1
            amax=max(amax,a)
            th=[Fr(hi,Ti) for Ti,hi in [(T0,h0),(T1,h1)] if Ti!=0]
            marg=r-max(th)
            if minmargin is None or marg<minmargin[0]: minmargin=(marg,m,q,mu,a)
        else:
          if q>=1 and d and e and Dp and T0:
            assert P==Fr(-d*g*g,T0) and P!=0, (m,q)
print("b",b,"Phi!=0 instances",cnt,"neg",bad,"case2",case2,"amax",amax,"min case2 margin P/Phi-max theta",minmargin)
