# (b,a)=(6,3) or (8,5): checks for the density statement (usage: checkb.py b Nq Nscan). Uses the recursion tables of Theorem red (rec.py, from identities.py).
import sys, random
from fractions import Fraction as F
from dens_tables import tables, ev
b=int(sys.argv[1]); a=b-3; Nq=int(sys.argv[2]); Nscan=int(sys.argv[3])
lo_I,hi_I={6:(F(-1,2),F(1,6)),8:(F(-1,10),F(1,10))}[b]
lead_min={6:2,8:4}[b]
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
viol=[q for q in range(2,Nq+1) if (lead(q)>=lead_min or is_pow(q)) and not (DS[q][1]!=0 and lo_I<=DS[q][0]<=hi_I)]
print('x_q in [%s,%s] for q<=%d with leading digit>=%d or q=b^k: violations'%(lo_I,hi_I,Nq,lead_min), len(viol))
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
L=[n for n in range(2,Nscan+1) if lead(n-1)>=lead_min]
zs=[n-1 for n in L if th(n)==0]
print('n<=%d, m=n-1 leading>=lead_min: C=0 occurrences %d, zeros m:'%(Nscan,badC), zs)
# window: reset word R=(r1,r2), choice e in {e1,e2}, then R again; Delta computed from the actual recursion (theta differences)
R,(e1,e2)={6:((2,3),(0,2)),8:((3,4),(1,2))}[b]
Dexp={6:F(-22642271,880517924),8:F(-1,6)}[b]
Delta=Dexp; print('Delta (claimed)=',Delta)
random.seed(3); errs=0; tested=0
for _ in range(200):
    hi=random.randrange(lead_min,b); lo=random.randrange(0,b**1)
    def mk(e):
        m=hi
        for d in (*R,e,*R): m=b*m+d
        return m*b+lo if b==6 else m
    n0,n2=mk(e1)+1,mk(e2)+1
    if max(n0,n2)>N: continue
    tested+=1; errs+= (th(n0)-th(n2)!=Delta)
print('window identity: tested',tested,'errors',errs)
# compare the singular orders found (leading digit >= lead_min) with Conjecture 11.1
def dg(m):
    d=[]
    while m: d.append(m%b); m//=b
    return d[::-1]
def conj(m):
    d=dg(m)
    if b==6: return m in (2,4,13)
    if d[0] not in (b-4,b-2) or any(e not in (1,3,b-4,b-2) for e in d): return False
    for i in range(1,len(d)):
        if d[i]==1 and d[i-1]!=b-4: return False
        if d[i]==b-2 and d[i-1]!=3: return False
    return True
pred=[n-1 for n in L if conj(n-1)]
print('agrees with Conjecture 11.1 (leading digit >= %d, n<=%d):'%(lead_min,Nscan), pred==zs, len(zs))
