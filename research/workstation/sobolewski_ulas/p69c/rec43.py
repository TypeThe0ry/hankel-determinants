# (4,3): projective exact recursion of (delta,tau) and (detH,S) using id_4_3 polynomials
from fractions import Fraction as F
import sys
N=int(sys.argv[1])
def nz(p):
    a,b=p
    if b!=0: return (F(a)/b,F(1))
    if a!=0: return (F(1),F(0))
    return (F(0),F(0))
DS={0:(F(1),F(0)),1:(F(0),F(1))}
def g(q): (d0,t0),(d1,t1)=DS[q],DS[q+1]; return d1*t0-d0*t1
Q=N//4+2
for q in range(2,Q+1):
    m,r=divmod(q,4); d0,t0=DS[m]; d1,t1=DS[m+1]; G=d1*t0-d0*t1
    if r==0: QQ=d0*d0-2*d0*t0+2*t0*t0; p=(-d0*(2*t0-d0)*QQ,-4*t0*(2*t0-d0)*QQ)
    elif r==1: p=(-t0*t0*G,-G*(d0*d0-4*d0*t0+6*t0*t0))
    elif r==2: p=(0,G*G)
    else: p=(t1*t1*G,G*(d1*d1-4*d1*t1+6*t1*t1))
    DS[q]=nz(p)
HS={1:(F(0),F(1))}  # det H_1 = c(0)=0, S_1=1
for n in range(2,N+1):
    q,r=divmod(n,4); n0=-(-n//4); d0,t0=DS[q]; d1,t1=DS[q+1]; G=d1*t0-d0*t1
    if r<=1: C=(2*t0-d0)*(d0*d0-2*d0*t0+2*t0*t0); E=-t0**3
    elif r==2: C=-t0*G; E=0
    else: C=-t1*G; E=0
    h,s=HS[n0]; HS[n]=nz((C*h-E*s,C*s))
def rep(n):
    s=''
    while n: s=str(n%4)+s; n//=4
    return s
Z=[n for n in range(1,N+1) if HS[n][0]==0 and (HS[n][1]!=0 or True) and not (HS[n]==(F(1),F(0)))]
print('NONZEROS',' '.join(rep(n) for n in range(1,N+1) if n not in set(Z)))
print('count zeros',len(Z))
print('Dzero pairs', ' '.join(rep(q) for q in range(1,Q) if DS[q]==(0,0))[:400])
def dcl(q):
    d,t=DS[q]
    if (d,t)==(0,0): return 'Z'
    if t==0: return 'I'
    return 'A' if d==0 else 'X'
def hcl(n):
    h,s=HS[n]
    if (h,s)==(0,0): return 'Z'
    if s==0: return 'S'
    if h==0: return '0'
    return '+' if h>0 else '-'
T={}
for n in range(2,N+1):
    q,r=divmod(n,4); n0=-(-n//4)
    key=(hcl(n0),dcl(q),dcl(q+1),r); T.setdefault(key,set()).add(hcl(n))
for k in sorted(T): print(k,T[k])
print('H classes count',{c:sum(1 for n in range(1,N+1) if hcl(n)==c) for c in 'ZS0+-'})
