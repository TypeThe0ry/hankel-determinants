import sys
from fractions import Fraction as F
from rec import tables, ev
from collections import Counter
b,a,Nq=8,5,int(sys.argv[1])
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
def P(m):
    d=dig(m)
    if d[0] not in (4,6) or any(e not in (1,3,4,6) for e in d): return False
    for i in range(1,len(d)):
        if d[i]==1 and d[i-1]!=4: return False
        if d[i]==6 and d[i-1]!=3: return False
    return True
degq=[q for q in range(1,Nq+1) if DS[q]==(F(0),F(0)) or DS[q][1]==0 or DS[q]==DS[q+1]]
print('degenerate q (pair) by leading digit:',Counter(dig(q)[0] for q in degq))
print('degenerate q with leading>=4:',[(q,dig(q)) for q in degq if dig(q)[0]>=4][:30])
print('min/max x for leading>=4:', min(DS[q][0] for q in range(1,Nq+1) if dig(q)[0]>=4 and DS[q][1]!=0), max(DS[q][0] for q in range(1,Nq+1) if dig(q)[0]>=4 and DS[q][1]!=0))
