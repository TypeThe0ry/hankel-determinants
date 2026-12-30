# Finite-automaton proof attempt of the converse of Conj 9.1 (a=b-3) for one base b, modulo primes.
# usage: modauto.py b p1 [p2 ...]
import sys
from fractions import Fraction as F
b=int(sys.argv[1]); primes=[int(x) for x in sys.argv[2:]]
sys.argv=[sys.argv[0],str(b),str(b-3),'10']
src=open('../fastrec.py').read().split("def c(m):")[0]
exec(src)
a=b-3
# integer polynomial tables: list of (coef, i, j) for x^i y^j with degrees dx,dy -> hom in d,t,dp,tp
def topoly(fr):
    c,dx,dy=fr
    L=[]
    for i in range(dx+1):
        for j in range(dy+1):
            if c[i][j]:
                assert c[i][j].denominator==1, c[i][j]
                L.append((int(c[i][j]),i,j))
    return L,dx,dy
TAB={}
for rho in range(b):
    A,A1,C,C1=tabs[rho]
    TAB[rho]=[topoly(z) for z in (A,A1,C,C1)]
def homp(P,d,t,dp,tp,p):
    L,dx,dy=P; s=0
    for c,i,j in L: s+=c*pow(d,i,p)*pow(t,dx-i,p)*pow(dp,j,p)*pow(tp,dy-j,p)
    return s%p
def nzp(x,y,p):
    x%=p;y%=p
    if y: return (x*pow(y,-1,p)%p,1)
    return (1,0) if x else (0,0)
def cnt(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def evp(rho,u,v,p):
    A0,A1,C0,C1=[homp(P,*u,*v,p) for P in TAB[rho]]
    return (A0,(A1-A0)%p),(C0,(C1-C0)%p)
def piat(qq,W,base,p):
    # pi_{b*base+... } helper: index n=b*q1+r with q1 in {base,base+1,...}; W dict q->pi
    q1,r=divmod(qq,b)
    (A,B),_=evp(r,W[q1],W[q1+1],p)
    return nzp(A,B,p)
def Hat(n,q1W,HW,p):
    q1,r=divmod(n,b); n0=-(-n//b)
    _,(C,E)=evp(r,q1W[q1],q1W[q1+1],p)
    h,s=HW[n0]
    return nzp(C*h-E*s,C*s,p)
# initial: direct values for small indices, per prime
def init(p):
    DS={0:(1,0),1:nzp(cnt(1)-cnt(0),1,p)}
    for q in range(2,4*b+4):
        DS[q]=piat(q,DS,None,p)
    HS={1:nzp(cnt(0),1,p)}
    for n in range(2,4*b+3):
        HS[n]=Hat(n,DS,HS,p)
    return DS,HS
INIT={p:init(p) for p in primes}
def state_of(m,p):
    DS,HS=INIT[p]
    return (DS[m],DS[m+1],DS[m+2],HS.get(m),HS[m+1])
def child(st,rho,p):
    pq,pq1,pq2,hq,hq1=st
    W={0:pq,1:pq1,2:pq2}
    # indices relative: q -> 0. child index bq+rho+i  = b*q'+r with q' in {0,1}
    def pi(k):
        q1,r=divmod(k,b); (A,B),_=evp(r,W[q1],W[q1+1],p); return nzp(A,B,p)
    H={0:hq,1:hq1}
    def hh(k):
        q1,r=divmod(k,b); n0=q1+(1 if r>=1 else 0)
        _,(C,E)=evp(r,W[q1],W[q1+1],p); h,s=H[n0]
        return nzp(C*h-E*s,C*s,p)
    return (pi(rho),pi(rho+1),pi(rho+2),hh(rho),hh(rho+1))
# DFA of conjectured zero set for b>=8 (Conjecture 9.1(iii)), over digits of m
lo,hi=4,b-5
def ldfa(s,e):
    if s=='ALL': return 'ALL'
    if s=='start':
        if e==0: return 'start'
        if 1<=e<=b-5: return 'ALL'
        if e in (b-4,b-2): return ('S',e)
        return 'OUT'
    if s=='OUT':
        return 'ALL' if lo<=e<=hi else 'OUT'
    last=s[1]
    if lo<=e<=hi: return 'ALL'
    if e==1: return ('S',1) if last==b-4 else 'OUT'
    if e==3: return ('S',3)
    if e==b-4: return ('S',b-4)
    if e==b-2: return ('S',b-2) if last==3 else 'OUT'
    return 'OUT'
def acc(s): return s!='OUT'
# brute check of DFA vs fastrec-based truth for small m is done separately.
# BFS over (L-state, tuple of mod-p states); m>=1 with leading digit nonzero
from collections import deque
seen=set(); dq=deque(); viol=[]
for e in range(1,b):
    ls=ldfa('start',e); key=(ls,tuple(state_of(e,p) for p in primes))
    if key not in seen: seen.add(key); dq.append((key,e))
while dq:
    (ls,sts),m=dq.popleft()
    zeros=[st[4][0]==0 for st in sts]   # H_{m+1} det component zero mod p
    # note (0,0) and (0,1) both have first comp 0
    if all(zeros) and not acc(ls): viol.append(m)
    if acc(ls) and not all(zeros): viol.append(('INL',m))
    if len(viol)>20: break
    for e in range(b):
        key=(ldfa(ls,e),tuple(child(st,e,p) for st,p in zip(sts,primes)))
        if key not in seen:
            seen.add(key); dq.append((key,m*b+e))
D='0123456789abcdefghij'
def rep(n):
    s=''
    while n: s=D[n%b]+s; n//=b
    return s or '0'
print('b',b,'primes',primes,'states',len(seen),'violations',len(viol),[rep(v) if isinstance(v,int) else (v[0],rep(v[1])) for v in viol[:20]])
