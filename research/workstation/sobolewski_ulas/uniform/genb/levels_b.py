import sys; from lib import *; import lib
from fractions import Fraction as Fr
b=int(sys.argv[1]); setb(b); c=b-1; J=int(sys.argv[2]); Q=int(sys.argv[3])
stat={}
def rec(key,ok):
    s=stat.setdefault(key,[0,0]); s[0]+=1; s[1]+= (0 if ok else 1)
for tau in range(b):
  m=b-tau
  for rho in range(b):
    for j in range(J):
      for q in range(0 if rho else 1, Q):
        k=b*j+tau; n=b*q+rho
        if k==0 and n<=1: continue
        h,T=hT(k,n)
        key=(tau,rho)
        if tau==0:
          if rho in (0,1):
            n0=q+rho; Dq,_=DS(j,q)
            if Dq==0: rec(key+('D0',),h==0 and T==0); continue
            h0,T0=hT(j,n0); s=sig(j,q)
            # h/T ratio
            rec(key+('th',), (T==0) == (T0==0) and (h*T0==T*h0+0 if False else Fr(h)* (1 if True else 1)==Fr(h)) )
            ok = (T*1==0)==(T0==0) and (h* (T0 if T0 else 1)) is not None
            if T0: ok = ok and Fr(h,T) == Fr(h0,T0)+Fr(b,2)*s if T else False
            else: ok = ok and T==0
            rec(key+('form',),ok)
          elif rho in (2,b-1):
            rec(key+('Tz',), T==0)
          else: rec(key+('zero',), h==0 and T==0)
          continue
        sp=sig(j+1,q)  # sigma' for B classes (size q)
        xe=lambda s_: tau+Fr(tau*(tau-1),2*c)*s_
        if rho==0 or rho==m+1:
          p=q if rho==0 else q+1
          D,_=DS(j,p); D1,_=DS(j+1,q)
          if D==0 or (tau>=2 and D1==0): rec(key+('skip',),True); continue
          h1,T1=hT(j+1,p)
          lam=xe(sig(j+1,q) if tau>=2 else 0)+2*m-b-Fr(m*(m+1),2*c)*sig(j,p)
          ok=((T==0)==(T1==0)) and (Fr(h,T)==Fr(h1,T1)+lam if T else True)
          if not T: ok = ok and ((h==0)==(h1==0))
          rec(key+('th',),ok)
        elif rho==1 or rho==m:
          p=q if rho==1 else q+1
          D,_=DS(j,p); D1,_=DS(j+1,q)
          if D==0 or (tau>=2 and D1==0): rec(key+('skip',),True); continue
          x=xe(sig(j+1,q) if tau>=2 else 0)+Fr(m*(m-1),2*c)*sig(j,p)
          Pv=P(j+1,m,q,x); Ph=Phi(j+1,q)
          ok=((T==0)==(Ph==0)) and (Fr(h,T)==Pv/Ph if T else (h==0)==(Pv==0))
          rec(key+('P',),ok)
        elif 2<=rho<=m-1:
          rec(key+('mid', 'T0' if T==0 else 'T!0', 'h0' if h==0 else 'h!0'),True)
        elif rho in (m+2,b-1):
          rec(key+('Tz',),T==0)
        else:
          rec(key+('zero',),h==0 and T==0)
for k_ in sorted(stat): print(k_,stat[k_])
