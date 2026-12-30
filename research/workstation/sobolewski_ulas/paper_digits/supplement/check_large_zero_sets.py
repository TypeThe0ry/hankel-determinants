# Theorem 6.1 (zero sets for (4,3), (5,3), (5,4)): checks the stated descriptions
# (1) against the proved recursions of Theorem 1.2 (exact, projectively normalized), n <= N1;
# (2) against det H_n modulo two primes, n <= N2.   Usage: python check_large_zero_sets.py N1 N2
import sys, re, os, sympy as sp
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from identities import data, detM, to_inv, d0,t0,d1,t1
from zero_sets import zeroset
N1,N2=int(sys.argv[1]),int(sys.argv[2])
PAT={(4,3):r'0|1\d*|2[12]*',(5,3):r'0|1\d*|22*',(5,4):r'0|[12]\d*|\d*2\d*|3[13]*'}
def rep(n,b):
    s=''
    while n: s=str(n%b)+s; n//=b
    return s or '0'
def nz(p):
    x,y=F(p[0]),F(p[1])
    if y!=0: return (x/y,F(1))
    if x!=0: return (F(1),F(0))
    return (F(0),F(0))
for (b,a),pat in PAT.items():
    PD,KD,PZ,KZ,w=data(b,a); Fn={}
    for rho in range(b):
        T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
        dd=to_inv(detM(PD,KD,T),b); tt=sp.expand(to_inv(detM(PD,KD+sp.ones(b,b),T),b)-dd)
        dz=to_inv(detM(PZ,KZ,TZ),b-1); wz=sp.expand(to_inv(detM(PZ,KZ+w*w.T,TZ),b-1)-dz)
        Fn[rho]=[sp.lambdify((d0,t0,d1,t1),e) for e in (dd,tt,dz,wz)]
    def c(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    DS={0:(F(1),F(0)),1:nz((c(1)-c(0),1))}
    for q in range(2,N1//b+3):
        m,r=divmod(q,b); DS[q]=nz((Fn[r][0](*DS[m],*DS[m+1]),Fn[r][1](*DS[m],*DS[m+1])))
    HS={1:nz((c(0),1))}
    for n in range(2,N1+1):
        q,r=divmod(n,b); n0=-(-n//b)
        C,E=F(Fn[r][2](*DS[q],*DS[q+1])),F(Fn[r][3](*DS[q],*DS[q+1]))
        h,s=HS[n0]; HS[n]=nz((C*h-E*s,C*s))
    bad1=[n for n in range(1,N1+1) if (HS[n][0]==0)!=bool(re.fullmatch(pat,rep(n-1,b)))]
    Z=set(zeroset(b,a,N2))
    bad2=[n for n in range(1,N2+1) if (n in Z)!=bool(re.fullmatch(pat,rep(n-1,b)))]
    print((b,a),'recursion n<=%d: %d disagreements;'%(N1,len(bad1)),'direct n<=%d: %d zeros, %d disagreements'%(N2,len(Z),len(bad2)),flush=True)
