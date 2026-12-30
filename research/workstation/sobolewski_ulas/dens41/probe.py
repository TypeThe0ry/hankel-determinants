import sys
from fractions import Fraction as F
from rec import tables, ev
b,a,Nq=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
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
def dig(m):
    d=[]
    while m: d.append(m%b); m//=b
    return d[::-1]
deg=[q for q in range(1,Nq+1) if DS[q]==(F(0),F(0)) or DS[q][1]==0]
eq=[q for q in range(1,Nq+1) if DS[q]==DS[q+1]]
from collections import Counter
print('degenerate (delta,tau)=(0,0) or tau=0:',len(deg),'leading digits',Counter(dig(q)[0] for q in deg))
print('x_q=x_{q+1}:',len(eq),'leading digits',Counter(dig(q)[0] for q in eq), eq[:20])
xs=Counter(str(DS[q][0]) for q in range(1,Nq+1) if DS[q][1]!=0)
print('most common x:',xs.most_common(8))
# chains: n=m+1 with leading digit of m >=2: check C!=0 at every level
HS={1:nz((c(0),1))}; badC=set()
N=b*Nq
for n in range(2,N+1):
    q,r=divmod(n,b); n0=-(-n//b)
    C,E=ev(tabs,r,DS[q],DS[q+1])[1]
    if C==0: badC.add(n)
lead2=[n for n in range(2,N+1) if dig(n-1)[0]>=2]
def chain_bad(n):
    while n>1:
        if n in badC: return True
        n=-(-n//b)
    return False
cb=[n for n in lead2 if chain_bad(n)]
print('C=0 at some level, m leading>=2:',len(cb),'of',len(lead2), [ (n-1, dig(n-1)) for n in cb[:10]])
