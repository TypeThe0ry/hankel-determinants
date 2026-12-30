import sys; sys.path.insert(0,'.')
from rc import *
from collections import Counter, defaultdict
JMAX=int(sys.argv[1]); QMAX=int(sys.argv[2])
def v2(x):
    x=fmpq(x); p,q=int(x.p),int(x.q); sgn=1 if p>0 else -1; p=abs(p); a=0
    while p%2==0: p//=2; a+=1
    while q%2==0: q//=2; a-=1
    return (sgn,a) if p==1 and q==1 else ('notpow2',str(x))
def sg(t,n):
    d=D(t,n); return fmpq(S(t,n),d) if d else None
def Phi(m,q): return pair(m,q)['Phi']
res=defaultdict(Counter); zero=Counter()
def rec(key,num,den,q):
    if den==0:
        zero[(key,num==0)]+=1; return
    sv=v2(fmpq(num)/den)
    if isinstance(sv[0],str): res[key][('BAD',sv)]+=1
    else: res[key][(sv[0] if key.startswith('T3j') else 0, sv[1]-2*q)]+=1
for j in range(0,JMAX+1):
  for q in range(0,QMAX+1):
    # triall (j>=1)
    if j>=1:
      Dq=D(j,q)
      rec('T3j_3u',T(3*j,3*q),Dq**2*T(j,q)*(-1)**q,q)
      rec('T3j_3u+1',T(3*j,3*q+1),Dq**2*T(j,q+1)*(-1)**q,q)
      zero[('T3j_3u+2 zero',T(3*j,3*q+2)==0)]+=1
      if Dq: rec('h3j_3u',h(3*j,3*q),Dq**2*(h(j,q)+fmpq(3,2)*sg(j,q)*T(j,q)),q)
    # red7all level 3j+1, pair level j+1
    m=j+1; Dq=D(j,q); Dq1=D(j,q+1)
    if Dq:
      lam=2-fmpq(3,2)*sg(j,q)
      rec('r7 det3q',h(3*j+1,3*q),Dq**2*(h(m,q)+lam*T(m,q)),q)
      rec('r7 det3q+1',h(3*j+1,3*q+1),Dq*P(m,q,2,1+sg(j,q)/2),q)
    rec('r7 T3q',T(3*j+1,3*q),Dq**2*T(m,q),q)
    rec('r7 T3q+1',T(3*j+1,3*q+1),Dq*Phi(m,q),q)
    if Dq1:
      rec('r7 det3q+2',h(3*j+1,3*q+2),Dq1*P(m,q,2,1+sg(j,q+1)/2),q)
    rec('r7 T3q+2',T(3*j+1,3*q+2),Dq1*Phi(m,q),q)
    # red8all level 3j+2
    E=D(j+1,q); Dj=D(j,q)
    if E and Dj:
      lam=1+(sg(j+1,q)-sg(j,q))/2
      rec('r8 det3p',h(3*j+2,3*q),E*Dj*(h(m,q)+lam*T(m,q)),q)
    rec('r8 T3p',T(3*j+2,3*q),E*Dj*T(m,q),q)
    if E:
      rec('r8 det3q+1',h(3*j+2,3*q+1),E*P(m,q,1,2+sg(j+1,q)/2),q)
    rec('r8 T3q+1',T(3*j+2,3*q+1),E*Phi(m,q),q)
    if E and Dq1:
      lam=1+(sg(j+1,q)-sg(j,q+1))/2
      rec('r8 det3q+2',h(3*j+2,3*q+2),E*Dq1*(h(m,q+1)+lam*T(m,q+1)),q)
    rec('r8 T3q+2',T(3*j+2,3*q+2),E*Dq1*T(m,q+1),q)
for k in sorted(res): print(k, dict(res[k]))
print('zero-denominator cases (key, numerator==0):',sorted(zero.items()))
