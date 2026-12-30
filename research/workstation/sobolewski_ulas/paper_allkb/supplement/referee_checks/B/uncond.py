import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
# test polynomial (denominator-free) versions when hypotheses fail
res={}
def chk(name,ok):
    res.setdefault(name,[0,0]); res[name][0 if ok else 1]+=1
for b in [3,4,5,6]:
  c=b-1
  for j in range(0,14 if b<6 else 9):
    m=j+1
    for tau in range(1,b):
      mu=b-tau; k=b*j+tau
      for q in range(0,5 if b<6 else 3):
        for rho in range(b):
          n=b*q+rho
          if n<1: continue
          hv=h(k,n,b); Tv=T(k,n,b)
          Dpq=D(m,q,b)
          # det L and 1^T adj L 1 for B all q: polynomial version:
          # h = detL*detMA(tau+y) - adjL*E_A ; detL ~ D'^{tau-1}, adjL ~ -tau(tau-1)/2c D'^{tau-2} S'
          if rho in (2,mu-1) and mu>=3:
              pp=q if rho==2 else q+1
              if G(j,q,b)!=0 and D(j,pp,b)!=0 and (tau==1 or Dpq!=0): continue
              f=Dpq**(tau-1)*D(j,pp,b)**(mu-3)*G(j,q,b)**2*Phi(m,q,b)
              ok = (f==0 and hv==0) or (f!=0 and cpow(Fr(hv)/f,c) is not None)
              chk(('mid-uncond',G(j,q,b)==0),ok and Tv==0)
              if not ok: print('mid fail',b,j,tau,q,rho,hv,f)
print(res)
