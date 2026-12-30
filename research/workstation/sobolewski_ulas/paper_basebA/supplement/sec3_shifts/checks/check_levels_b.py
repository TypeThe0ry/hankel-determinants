# Proposition levels (general b): every listed residue, exact up to a common factor +-c^e in h and T.
# usage: python check_levels_b.py b J Q
import sys; from lib import *; import lib
from fractions import Fraction as Fr
b=int(sys.argv[1]); setb(b); c=b-1; J=int(sys.argv[2]); Q=int(sys.argv[3])
def cpow(r):
    """r = +-c^e for an integer e?"""
    if r==0: return False
    r=abs(Fr(r))
    while r.numerator%c==0 and r.numerator>0: r/=c
    while r.denominator%c==0: r*=c
    return r==1
def same_factor(h,T,hp,Tp):
    # (h,T) = f*(hp,Tp) with f = +-c^e (also when some are zero)
    if hp==0 and Tp==0: return h==0 and T==0
    f = Fr(h,hp) if hp!=0 else Fr(T,Tp)
    return cpow(f) and h==f*hp and T==f*Tp
stat={}; bad=0
def rec(key,ok,info):
    global bad
    s=stat.setdefault(key,[0,0]); s[0]+=1
    if not ok:
        s[1]+=1; bad+=1
        if bad<15: print('BAD',key,info)
for j in range(J):
  D=lambda p:DS(j,p)[0]; S=lambda p:DS(j,p)[1]; D1=lambda p:DS(j+1,p)[0]
  for q in range(0,Q):
    for tau in range(b):
      mu=b-tau; k=b*j+tau
      for rho in range(b):
        n=b*q+rho
        if n==0 or (k==0 and n==1): continue
        h,T=hT(k,n)
        if tau==0:
          if rho in (0,1):
            if D(q)==0: continue
            hj,Tj=hT(j,q+rho); pre=D(q)**(b-1)
            hp=pre*(hj+Fr(b,2)*sig(j,q)*Tj); Tp=pre*Tj
            rec(('a01',),same_factor(h,T,hp,Tp),(j,q,rho))
          elif rho in (2,b-1):
            p=q if rho==2 else q+1
            hp=hT(j,q+1)[1]*G(j,q)**2*D(p)**(b-3)
            rec(('a2',),T==0 and same_factor(h,0,hp,0) if hp else (T==0 and h==0),(j,q,rho))
          continue
        F=lambda: D1(q)**(tau-1)
        if tau>=2 and D1(q)==0: continue
        x0=tau+Fr(tau*(tau-1),2*c)*(sig(j+1,q) if tau>=2 else 0)
        if rho==0 or (tau>=2 and rho==mu+1):
          p=q if rho==0 else q+1
          if D(p)==0: continue
          lam=x0+2*mu-b-Fr(mu*(mu+1),2*c)*sig(j,p)
          h1,T1=hT(j+1,p); pre=F()*D(p)**mu
          rec(('th',),same_factor(h,T,pre*(h1+lam*T1),pre*T1),(j,q,tau,rho))
        elif rho==1 or rho==mu:
          p=q if rho==1 else q+1
          if D(p)==0: continue
          x=x0+Fr(mu*(mu-1),2*c)*sig(j,p)
          pre=F()*D(p)**(mu-1)
          rec(('P',),same_factor(h,T,pre*P(j+1,mu,q,x),pre*Phi(j+1,q)),(j,q,tau,rho))
        elif mu>=3 and rho in (2,mu-1):
          if G(j,q)==0: continue
          pp=q if rho==2 else q+1
          hp=F()*D(pp)**(mu-3)*G(j,q)**2*Phi(j+1,q); hp2=D1(q)**tau*D(pp)**(mu-3)*G(j,q)**3
          rec(('mid',),T==0 and same_factor(h,0,hp,0) and cpow(Fr(hp,hp2)),(j,q,tau,rho))
        elif tau>=3 and rho in (mu+2,b-1):
          p=q if rho==mu+2 else q+1
          hp=hT(j+1,q+1)[1]*D(q+1)**mu*G(j+1,q)**2*D1(p)**(tau-3)
          rec(('tz',),T==0 and (same_factor(h,0,hp,0) if hp else h==0),(j,q,tau,rho))
        else:
          rho2=(rho+tau)%b
          rec(('zero',),3<=rho<=b-2 and 3<=rho2<=b-2 and h==0 and T==0,(j,q,tau,rho))
print('b=%d J=%d Q=%d'%(b,J,Q), {k:v for k,v in sorted(stat.items())}, 'bad',bad)
