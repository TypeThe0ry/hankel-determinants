# Section 11: (1) sign of theta_n via the recursions (pairs listed in the paper, n<=2e4);
# (2) mod-p automaton for (b,a)=(8,5), p=19: reachable states and states with det=0 outside Conjecture 11.1.
# usage: python3 modp_and_signs.py   (needs python-flint)
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
def tables(b,a):
    g={}; sys.argv=['x',str(b),str(a),'10']
    exec(SRC.split('def c(m):')[0], g); return g
SRC=r'''
# tables of Theorem red via Lemma eval (first formula) + exact interpolation; then recursions. usage: fastrec.py b a N
import sys, flint
from fractions import Fraction as F
pass
from identities import data
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
PD,KD,PZ,KZ,w=data(b,a)
def M(S): return [[int(S[i,j]) for j in range(S.shape[1])] for i in range(S.shape[0])]
PD,KD,PZ,KZ=M(PD),M(KD),M(PZ),M(KZ); w=[int(v) for v in w]
KD1=[[KD[i][j]+1 for j in range(b)] for i in range(b)]
KZ1=[[KZ[i][j]+w[i]*w[j] for j in range(b-1)] for i in range(b-1)]
def psi(P,K,T,x,y):
    m=len(P); Pm=flint.fmpq_mat(P); A=flint.fmpq_mat([[y*P[i][j]+K[i][j] for j in range(m)] for i in range(m)])
    Ai=A.inv(); Pi=Pm.inv(); lam=y-x
    B=flint.fmpq_mat([[Pi[i,j]-lam*Ai[i,j] for j in T] for i in T]) if T else None
    return A.det()*(B.det() if T else 1)/Pm.det()
def fit(P,K,T):
    m=len(P); t=len(T); dx,dy=t,m-t
    xs=[flint.fmpq(11*k+3,13) for k in range(dx+1)]; ys=[flint.fmpq(-7*k-5,11) for k in range(dy+1)]
    V=[[psi(P,K,T,x,y) for y in ys] for x in xs]
    # coefficients c[i][j] of x^i y^j: solve tensor Vandermonde
    Vx=flint.fmpq_mat([[x**i for i in range(dx+1)] for x in xs]).inv(); Vy=flint.fmpq_mat([[y**j for j in range(dy+1)] for y in ys]).inv()
    Vm=flint.fmpq_mat(V)
    C=Vx*Vm*Vy.transpose()
    return [[F(int(C[i,j].p),int(C[i,j].q)) for j in range(dy+1)] for i in range(dx+1)],dx,dy
def hom(c,dx,dy,d,t,dp,tp):
    # sum c_ij x^i y^j * t^dx tp^dy with x=d/t,y=dp/tp
    return sum(c[i][j]*d**i*t**(dx-i)*dp**j*tp**(dy-j) for i in range(dx+1) for j in range(dy+1) if c[i][j])
tabs={}
for rho in range(b):
    T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
    A=fit(PD,KD,T); A1=fit(PD,KD1,T); C=fit(PZ,KZ,TZ); C1=fit(PZ,KZ1,TZ)
    tabs[rho]=(A,A1,C,C1)
def ev(rho,p,pp):
    A,A1,C,C1=tabs[rho]; args=(*p,*pp)
    a0=hom(*A,*args); a1=hom(*A1,*args); c0=hom(*C,*args); c1=hom(*C1,*args)
    return (a0,a1-a0),(c0,c1-c0)
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def nz(p):
    x,y=F(p[0]),F(p[1])
    return (x/y,F(1)) if y else ((F(1),F(0)) if x else (F(0),F(0)))
DS={0:(F(1),F(0)),1:nz((c(1)-c(0),1))}
for q in range(2,N//b+3):
    m,r=divmod(q,b); DS[q]=nz(ev(r,DS[m],DS[m+1])[0])
HS={1:nz((c(0),1))}
for n in range(2,N+1):
    q,r=divmod(n,b); n0=-(-n//b)
    C,E=ev(r,DS[q],DS[q+1])[1]
    h,s=HS[n0]; HS[n]=nz((C*h-E*s,C*s))
D='0123456789abcdefghij'
def rep(n):
    s=''
    while n: s=D[n%b]+s; n//=b
    return s or '0'
print('nonzero m:',' '.join(rep(n-1) for n in range(1,N+1) if HS[n][0]!=0))
print('Zq:',' '.join(rep(q) for q in range(1,N//b) if DS[q]==(0,0)))
neg=[n for n in range(1,N+1) if HS[n][1]!=0 and HS[n][0]/HS[n][1]<0]
print('neg theta count',len(neg),'first',[rep(n-1) for n in neg[:30]])
xs=[DS[q][0] for q in DS if DS[q][1]!=0]
print('x range',float(min(xs)),float(max(xs)))
th=sorted((abs(HS[n][0]/HS[n][1]),n) for n in range(1,N+1) if HS[n][1]!=0 and HS[n][0]!=0)
print('min |theta|',[(float(t),rep(n-1)) for t,n in th[:8]])
'''
from fractions import Fraction as F
def signs(b,a,N):
    g={}; sys.argv=['x',str(b),str(a),str(N)]
    exec(SRC.split("D='0123")[0], g); HS=g['HS']
    pos=sum(1 for n in range(2,N+1) if HS[n][1]!=0 and HS[n][0]!=0 and HS[n][0]/HS[n][1]>0)
    neg=sum(1 for n in range(2,N+1) if HS[n][1]!=0 and HS[n][0]!=0 and HS[n][0]/HS[n][1]<0)
    return pos,neg
for b,a in [(6,1),(6,2),(6,3),(7,1),(7,2),(7,3),(8,2),(8,3)]:
    print('(b,a)=(%d,%d): theta>0 for %d n, theta<0 for %d n (n<=20000)'%((b,a)+signs(b,a,20000)),flush=True)
b=8; primes=[19]
g=tables(b,b-3); tabs=g['tabs']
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
