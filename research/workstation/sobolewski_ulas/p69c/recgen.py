# projective exact recursion for (b,a) using identities.py polynomials; class automaton
import sys, sympy as sp
from fractions import Fraction as F
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from identities import data, detM, to_inv, d0,t0,d1,t1
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
PD,KD,PZ,KZ,w=data(b,a)
Fn={}
for rho in range(b):
    T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
    dd=to_inv(detM(PD,KD,T),b); tt=sp.expand(to_inv(detM(PD,KD+sp.ones(b,b),T),b)-dd)
    dz=to_inv(detM(PZ,KZ,TZ),b-1); wz=sp.expand(to_inv(detM(PZ,KZ+w*w.T,TZ),b-1)-dz)
    assert all(sp.denom(sp.together(e))==1 or sp.denom(sp.together(e)).is_number for e in (dd,tt,dz,wz)), 'non-polynomial'
    Fn[rho]=[sp.lambdify((d0,t0,d1,t1),e) for e in (dd,tt,dz,wz)]
def nz(p):
    x,y=F(p[0]),F(p[1])
    if y!=0: return (x/y,F(1))
    if x!=0: return (F(1),F(0))
    return (F(0),F(0))
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
DS={0:(F(1),F(0)),1:nz((c(1)-c(0),1))}
for q in range(2,N//b+3):
    m,r=divmod(q,b); DS[q]=nz((Fn[r][0](*DS[m],*DS[m+1]),Fn[r][1](*DS[m],*DS[m+1])))
HS={1:nz((c(0),1))}
for n in range(2,N+1):
    q,r=divmod(n,b); n0=-(-n//b)
    C,E=F(Fn[r][2](*DS[q],*DS[q+1])),F(Fn[r][3](*DS[q],*DS[q+1]))
    h,s=HS[n0]; HS[n]=nz((C*h-E*s,C*s))
def rep(n):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
Z=[n for n in range(1,N+1) if HS[n][0]==0 and HS[n]!=(1,0)]
print(b,a,'zeros',len(Z)); print('n-1 of zeros:',' '.join(rep(n-1) for n in Z if n<=b**4+5))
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
TD={}
for q in range(2,N//b+2):
    m,r=divmod(q,b); TD.setdefault((dcl(m),dcl(m+1),r),set()).add(dcl(q))
print('D transitions'); [print(k,v) for k,v in sorted(TD.items())]
T={}
for n in range(2,N+1):
    q,r=divmod(n,b); n0=-(-n//b)
    T.setdefault((hcl(n0),dcl(q),dcl(q+1),r),set()).add(hcl(n))
print('H transitions'); [print(k,v) for k,v in sorted(T.items()) if k[0]!='Z']
xs=[DS[q][0] for q in DS if dcl(q) in 'AX']; print('x range',float(min(xs)),float(max(xs)))
print('H classes',{c:sum(1 for n in range(1,N+1) if hcl(n)==c) for c in 'ZS0+-'})
