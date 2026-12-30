import sys; sys.path.insert(0,'.')
from rc import *
from collections import Counter
MMAX=int(sys.argv[1]); QMAX=int(sys.argv[2])
def sg(t,n):
    d=D(t,n); return fmpq(S(t,n),d) if d else None
def dec(m):
    a=0
    while m>0 and m%3==0: m//=3; a+=1
    return a,m
sa=[fmpq(2*3**a,3**(a+1)-1) for a in range(8)]
ca=[fmpq(-5,2)]
for a in range(7): ca.append(ca[-1]+fmpq(3,2)*sa[a]+fmpq(2,(3**(a+1)-1)*(3**(a+2)-1)))
c=Counter()
for m in range(3,MMAX+1,3):
  for q in range(1,QMAX+1):
    a,q0=dec(q)
    if q0%3==0 or m%(3**(a+1)): continue
    m1=m//3**(a+1); q1=q0//3
    p=pair(m,q)
    if not(p['d'] and p['e'] and p['Phi']): c['skip']+=1; continue
    A=sg(m1,q1+1) if q0%3==2 else sg(m1,q1); Bv=sg(m1-1,q1+1)
    if A is None or Bv is None: c['skip-sig']+=1; continue
    Th=th(m1,q1+1)
    ok=True
    for mu in (1,2):
        for x in (fmpq(0),fmpq(1)):
            ok = ok and P(m,q,mu,x)/p['Phi']==x+Th+A/2-Bv/2-sa[a]/2*mu*mu+3*sa[a]*mu+ca[a]-1
    c[(a,'T0=0' if p['T0']==0 else 'T1=0', ok)]+=1
print(c)
print('D1_3=',D(1,3),'Phi2_3=',pair(2,3)['Phi'],'T4_10=',T(4,10))
