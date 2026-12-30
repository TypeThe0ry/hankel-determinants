import sys; sys.path.insert(0,'.')
from rc import *
from collections import Counter
def sg(t,n):
    d=D(t,n); return fmpq(S(t,n),d) if d else fmpq(0)
bad=[]; cnt=Counter(); signs=Counter()
TMAX=int(sys.argv[1]); NMAX=int(sys.argv[2])
for t in range(TMAX+1):
  s,tau=divmod(t,3)
  for n in range(NMAX+1):
    q,rho=divmod(n,3)
    Ds,Ds1=lambda k:D(s,k), lambda k:D(s+1,k)
    kap=None
    if tau==0:
      if rho==0: pred=Ds(q)**3; kap=1+3*sg(s,q)
      elif rho==1: pred=G(s,q)**2*Ds(q)
      else: pred=G(s,q)**2*Ds(q+1)
    elif tau==1:
      if rho==0: pred=Ds(q)**2*Ds1(q); kap=1+2*sg(s,q)+sg(s+1,q)
      elif rho==1: pred=G(s,q)**2*Ds1(q)
      else: pred=Ds(q+1)**2*Ds1(q); kap=1+2*sg(s,q+1)+sg(s+1,q)
    else:
      if rho==0: pred=Ds(q)*Ds1(q)**2; kap=1+sg(s,q)+2*sg(s+1,q)
      elif rho==1: pred=Ds(q+1)*Ds1(q)**2; kap=1+sg(s,q+1)+2*sg(s+1,q)
      else: pred=G(s+1,q)**2*Ds(q+1)
    val=D(t,n)
    full=pred*kap if kap is not None else fmpq(pred)
    ok=abs(fmpq(val))==abs(full)
    if val!=0 and ok: signs[(tau,rho,val*full>0)]+=1
    sigok=True
    if val!=0:
      sv=fmpq(S(t,n),val)
      sigok = (sv==1-1/kap) if kap is not None else (sv==1)
      if not (0<=sv<=1): bad.append(('sigrange',t,n,sv))
    else:
      if S(t,n)!=0: bad.append(('S!=0',t,n))
    cnt[(tau,rho,ok,sigok)]+=1
    if not(ok and sigok): bad.append((t,n,val,str(full),sigok))
print(sorted(cnt.items())); print('bad',bad[:20]); print(sorted(signs.items()))
