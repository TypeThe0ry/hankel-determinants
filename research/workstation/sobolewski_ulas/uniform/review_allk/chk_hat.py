import sys; sys.path.insert(0,'.')
from rc import *
from collections import Counter
MMAX=int(sys.argv[1]); QMAX=int(sys.argv[2])
def sg(t,n):
    d=D(t,n); return fmpq(S(t,n),d) if d else None
def dec(m):
    a=0
    while m%3==0: m//=3; a+=1
    return a,m
sa=[fmpq(2*3**a,3**(a+1)-1) for a in range(8)]
ca=[fmpq(-5,2)]
for a in range(7): ca.append(ca[-1]+fmpq(3,2)*sa[a]+fmpq(2,(3**(a+1)-1)*(3**(a+2)-1)))
cnt=Counter(); ex=[]
for m in range(2,MMAX+1):
  a,m0=dec(m)
  if m0%3!=2: continue
  j=(m0-2)//3
  for q in range(1,QMAX+1):
    b_,q0=dec(q)
    if b_!=a or q0%3!=2: continue
    u=(q0-2)//3
    p=pair(m,q)
    reg=all(p[k]!=0 for k in ('d','e','T0','T1','Phi'))
    if not reg: cnt['nonregular']+=1; continue
    Phi=p['Phi']; Y=fmpq(p['G']*p['g'],Phi)
    X1=fmpq(p['d']*p['T1'],Phi); X2=1-X1; r=X1/X2
    Th=th(j+1,u+1); s=sg(j,u+1)
    okf=True
    for mu in (1,2):
      for x in (fmpq(0),fmpq(1)):
        lhs=P(m,q,mu,x)/Phi
        rhs=x+Th-fmpq(3,2)*s-sa[a]/2*mu*mu+3*sa[a]*mu+ca[a]
        okf = okf and lhs==rhs
    key=(a, 'G=0' if p['G']==0 else 'G!=0', Y==fmpq(-1,3**(a+1)-1), okf, 'r>=0' if r>=0 else 'r<0')
    cnt[key]+=1
    if p['G']==0 and len(ex)<6: ex.append((m,q,str(r),str(Y)))
    if a==0 and p['G']!=0:
        t=sg(j+1,u); tp=sg(j+1,u+1); K=1+2*s+t; Kp=1+2*s+tp
        U=X1*(fmpq(p['S1'],p['e'])-fmpq(p['S0'],p['d'])); Ut=X2*(fmpq(p['S1'],p['e'])-fmpq(p['S0'],p['d']))
        cnt[('a0 U=-1/K\', Ut=1/K',U==-1/Kp and Ut==1/K)]+=1
for k in sorted(cnt,key=str): print(k,cnt[k])
print('regular hat pairs with G=0 (m,q,r\',Y):',ex)
