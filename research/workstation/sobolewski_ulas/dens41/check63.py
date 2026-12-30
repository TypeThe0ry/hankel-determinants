# (b,a)=(6,3): checks for the density statement. Uses the recursion tables of Theorem red (rec.py, from identities.py).
import sys, random
from fractions import Fraction as F
from rec import tables, ev
b,a=6,3; Nq=int(sys.argv[1]); Nscan=int(sys.argv[2])
tabs=tables(b,a)
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def nz(p):
    x,y=F(p[0]),F(p[1])
    return (x/y,F(1)) if y else ((F(1),F(0)) if x else (F(0),F(0)))
DS={0:(F(1),F(0)),1:nz((c(1)-c(0),1))}
for q in range(2,Nq+2):
    m,r=divmod(q,b); DS[q]=nz(ev(tabs,r,DS[m],DS[m+1])[0])
def lead(m):
    while m>=b: m//=b
    return m
def is_pow(q):
    while q>1 and q%b==0: q//=b
    return q==1
viol=[q for q in range(2,Nq+1) if (lead(q)>=2 or is_pow(q)) and not (DS[q][1]!=0 and F(-1,2)<=DS[q][0]<=F(1,6))]
print('x_q in [-1/2,1/6] for q<=%d with leading digit>=2 or q=6^k: violations'%Nq, len(viol))
theta={1:F(0)}; badC=0
def th(n):
    if n in theta: return theta[n]
    q,r=divmod(n,b); C,E=ev(tabs,r,DS[q],DS[q+1])[1]
    global badC
    if C==0: badC+=1; return None
    t0=th(-(-n//b))
    theta[n]=None if t0 is None else t0-E/C
    return theta[n]
N=b*Nq
L=[n for n in range(2,Nscan+1) if lead(n-1)>=2]
zs=[n-1 for n in L if th(n)==0]
print('n<=%d, m=n-1 leading>=2: C=0 occurrences %d, zeros m:'%(Nscan,badC), zs)
# window 2,3,e,2,3 (top->bottom), e in {0,2}
f1=lambda x:(2*x**3-2*x+1)/(x**4+9*x**2-2*x-9); f2=lambda x:(2*x-1)/(x**2+4*x+10)
gA=lambda x:-(x**4-2*x**2+2*x+1)/((x-2)*(x**2-x+1)*(x**2+3*x+3)); gB=lambda x:x/(3*x**2+1); gC=lambda x:-1/(x-4)
u,v=F(1,6),f2(F(1,6))
t0=gA(u)+gC(f1(u))+gC(f2(f1(u)))      # e=0: state after 0 is (u/6,f1(u)); digit 2 uses u-component; digit 3 uses v-component after digit 2
s=(u/6,f1(u)); tA=gA(u)+gC(s[0]); s=(f2(s[0]),F(1,6)); tA+=gC(s[1])
tB=gC(u); s=(f2(u),F(1,6)); tB+=gC(s[0]); s=(f2(s[0]),F(1,6)); tB+=gC(s[1])
Delta=tA-tB; print('Delta=',Delta)
random.seed(3); errs=0; tested=0
for _ in range(200):
    hi=random.randrange(2,b); lo=random.randrange(0,b**1)
    def mk(e):
        m=hi
        for d in (2,3,e,2,3): m=b*m+d
        return m*b+lo
    n0,n2=mk(0)+1,mk(2)+1
    if n2>N: continue
    tested+=1; errs+= (th(n0)-th(n2)!=Delta)
print('window identity: tested',tested,'errors',errs)
