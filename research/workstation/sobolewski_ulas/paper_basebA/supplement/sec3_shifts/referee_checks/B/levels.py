import sys; sys.path.insert(0,__import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from lib import *
def formula(b,j,tau,q,rho):
    c=b-1; mu=b-tau
    Dq=D(j,q,b); Dq1=D(j,q+1,b)
    if tau==0:
        if rho in (0,1):
            if Dq==0: return None
            return (Dq**(b-1)*(h(j,q+rho,b)+Fr(b,2)*sig(j,q,b)*T(j,q+rho,b)), Dq**(b-1)*T(j,q+rho,b))
        if rho in (2,b-1):
            p=q if rho==2 else q+1
            return (T(j,q+1,b)*G(j,q,b)**2*D(j,p,b)**(b-3), 0)
        return 'skip'
    m=j+1
    Dpq=D(m,q,b)
    if tau>=2 and Dpq==0: return None
    sp=sig(m,q,b) if tau>=2 else 0
    x0=tau+Fr(tau*(tau-1),2*c)*sp; F=Dpq**(tau-1)
    if rho==0:
        if Dq==0: return None
        lam=mu+Fr(tau*(tau-1),2*c)*sp-Fr(mu*(mu+1),2*c)*sig(j,q,b)
        return (F*Dq**mu*(h(m,q,b)+lam*T(m,q,b)), F*Dq**mu*T(m,q,b))
    if rho==mu+1 and tau>=2:
        if Dq1==0: return None
        lam=mu+Fr(tau*(tau-1),2*c)*sp-Fr(mu*(mu+1),2*c)*sig(j,q+1,b)
        return (F*Dq1**mu*(h(m,q+1,b)+lam*T(m,q+1,b)), F*Dq1**mu*T(m,q+1,b))
    if rho==1:
        if Dq==0: return None
        x=x0+Fr(mu*(mu-1),2*c)*sig(j,q,b)
        return (F*Dq**(mu-1)*P(m,mu,q,x,b), F*Dq**(mu-1)*Phi(m,q,b))
    if rho==mu and mu>=2:
        if Dq1==0: return None
        x=x0+Fr(mu*(mu-1),2*c)*sig(j,q+1,b)
        return (F*Dq1**(mu-1)*P(m,mu,q,x,b), F*Dq1**(mu-1)*Phi(m,q,b))
    if rho in (2,mu-1) and mu>=3:
        pp=q if rho==2 else q+1
        if G(j,q,b)==0 or D(j,pp,b)==0: return None
        f1=F*D(j,pp,b)**(mu-3)*G(j,q,b)**2*Phi(m,q,b)
        f2=Dpq**tau*D(j,pp,b)**(mu-3)*G(j,q,b)**3
        return (f1,0,f2)
    if rho in (mu+2,b-1) and tau>=3:
        p=q if rho==mu+2 else q+1
        if Dq1==0: return None
        return (T(m,q+1,b)*Dq1**mu*G(m,q,b)**2*D(m,p,b)**(tau-3), 0)
    return 'skip'
bad=[]; stats={}
expo={}
for b in [3,4,5,6,7]:
  c=b-1
  for j in range(0, 14 if b<6 else 8):
    for tau in range(b):
      k=b*j+tau
      for q in range(0, 5 if b<6 else 3):
        for rho in range(b):
          n=b*q+rho
          if n<1: continue
          f=formula(b,j,tau,q,rho)
          if f=='skip':
              stats['skip']=stats.get('skip',0)+1; continue
          if f is None: stats['hyp']=stats.get('hyp',0)+1; continue
          hv=h(k,n,b); Tv=T(k,n,b)
          ok=True
          if f[0]==0: ok = hv==0; e1=None
          else:
              e1=cpow(Fr(hv)/Fr(f[0]),c); ok = e1 is not None
          if f[1]==0: ok = ok and Tv==0
          else:
              e2=cpow(Fr(Tv)/Fr(f[1]),c); ok= ok and e2 is not None and (e1 is None or e1==e2)
          if len(f)==3 and f[2]!=0 and hv!=0:
              ok = ok and cpow(Fr(hv)/Fr(f[2]),c) is not None
          if e1 is not None:
              expo.setdefault((b,tau,rho,q),set()).add(e1)
          stats['ok' if ok else 'bad']=stats.get('ok' if ok else 'bad',0)+1
          if not ok: bad.append((b,j,tau,q,rho,hv,Tv,f))
print(stats); print(bad[:20])
multi={kk:v for kk,v in expo.items() if len(v)>1}
print('exponent/sign not depending only on sizes:',list(multi.items())[:20])
