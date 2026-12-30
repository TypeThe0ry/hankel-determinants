# search for reset words (digit words of m whose pair-state map is constant) and windows for (b,a)
import sys, random, itertools
from fractions import Fraction as F
from rec import tables, ev
b,a=int(sys.argv[1]),int(sys.argv[2]); L=int(sys.argv[3]) if len(sys.argv)>3 else 2
tabs=tables(b,a)
def norm(p):
    x,y=p
    return (F(1),F(0)) if y==0 and x!=0 else ((F(0),F(0)) if y==0 else (x/y,F(1)))
def step(s,dig):
    # s=(P(m'),P(m'+1)) as projective pairs (delta,tau); child m=b m'+dig; returns child pair and increment -E/C
    p0,p1=s
    # x_{b m'+dig}: rho=dig with q=m'; x_{b m'+dig+1}: rho=dig+1 with q=m' (dig<b-1) or rho=0 with q=m'+1
    c0=norm(ev(tabs,dig,p0,p1)[0])
    if dig<b-1: c1=norm(ev(tabs,dig+1,p0,p1)[0])
    else: c1=norm(ev(tabs,0,p1,None if False else p1)[0]) if False else None
    if dig==b-1:
        # need P(m'+2) for rho=0 at q=m'+1: rho=0 uses only (delta_q,tau_q) (bidegree (b,0))
        c1=norm(ev(tabs,0,p1,(F(1),F(1)))[0])
    # increment: n=m+1=b q+rho with rho=dig+1 (q=m') or rho=0 (q=m'+1)
    if dig<b-1: C,E=ev(tabs,dig+1,p0,p1)[1]
    else: C,E=ev(tabs,0,p1,(F(1),F(1)))[1]
    return (c0,c1),(None if C==0 else -E/C)
random.seed(1)
states=[]
while len(states)<6:
    u,v=F(random.randint(-9,9),random.randint(1,9)),F(random.randint(-9,9),random.randint(1,9))
    if u!=v: states.append(((u,F(1)),(v,F(1))))
consts={}
for Lw in range(1,L+1):
    for w in itertools.product(range(b),repeat=Lw):
        outs=set()
        for s in states:
            for d in w: s,_=step(s,d)
            outs.add(s)
        if len(outs)==1: consts[w]=outs.pop()
print('reset words (top->bottom) up to length',L,':',{w:(str(c[0][0]),str(c[1][0])) for w,c in list(consts.items())[:20]}, len(consts))
if len(sys.argv)>4:
    w=tuple(int(c) for c in sys.argv[4])
    for s in states[:3]:
        t=s
        for d in w: t,inc=step(t,d); print(d,[str(z[0]) for z in t],inc)
        print('--')
