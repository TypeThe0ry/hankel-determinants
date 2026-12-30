# det H_n mod p via proved recursions (projective classes mod p); zero sets and intersections
import sys, sympy as sp
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
from identities import data, detM, to_inv, d0,t0,d1,t1
b,a,N=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); primes=[int(x) for x in sys.argv[4].split(',')]
PD,KD,PZ,KZ,w=data(b,a); polys={}
for rho in range(b):
    T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
    dd=to_inv(detM(PD,KD,T),b); tt=sp.expand(to_inv(detM(PD,KD+sp.ones(b,b),T),b)-dd)
    dz=to_inv(detM(PZ,KZ,TZ),b-1); wz=sp.expand(to_inv(detM(PZ,KZ+w*w.T,TZ),b-1)-dz)
    polys[rho]=[sp.Poly(e,d0,t0,d1,t1) for e in (dd,tt,dz,wz)]
def mk(P,p):
    terms=[(m,int(c)%p) for m,c in P.terms()]
    def f(x0,y0,x1,y1):
        s=0
        for (i,j,k,l),c in terms: s+=c*pow(x0,i,p)*pow(y0,j,p)*pow(x1,k,p)*pow(y1,l,p)
        return s%p
    return f
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
res={}
import sys as _s
for p in primes:
    F={r:[mk(P,p) for P in polys[r]] for r in range(b)}
    def nz(x,y):
        x%=p;y%=p
        if y: return (x*pow(y,p-2,p)%p,1)
        if x: return (1,0)
        return (0,0)
    DS={0:(1,0),1:nz(c(1)-c(0),1)}
    for q in range(2,N//b+3):
        m,r=divmod(q,b); A=DS[m]+DS[m+1]; DS[q]=nz(F[r][0](*A),F[r][1](*A))
    HS={1:nz(c(0),1)}
    for n in range(2,N+1):
        q,r=divmod(n,b); n0=-(-n//b); A=DS[q]+DS[q+1]
        C,E=F[r][2](*A),F[r][3](*A); h,s=HS[n0]; HS[n]=nz(C*h-E*s,C*s)
    res[p]=set(n for n in range(1,N+1) if HS[n][0]==0)
    print(p,len(res[p]),flush=True)
S=None
for p in primes:
    S=res[p] if S is None else S&res[p]
    print('after',p,len(S),sorted(S)[:15],flush=True)
