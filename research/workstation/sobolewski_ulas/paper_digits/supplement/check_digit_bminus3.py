# Section 11, digit a=b-3: data behind Conjecture conj:bminus3.  Usage: python check_digit_bminus3.py b N
# The coefficients A,B,C,E of Theorem 1.2 are obtained from the first formula of Lemma 7.2 (exact rational
# arithmetic) and interpolated as bihomogeneous polynomials of bidegree (t, m-t); the recursions are then
# evaluated exactly (pairs normalized projectively) and the zero set {m=n-1 : det H_n=0}, n<=N, is compared
# with the description of the conjecture.  Also reports min |theta_n| over theta_n != 0 and the number of n
# with theta_n < 0.
import sys, os, flint
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from identities import data
b,N=int(sys.argv[1]),int(sys.argv[2]); a=b-3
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
    xs=[flint.fmpq(k+2,7) for k in range(dx+2)]; ys=[flint.fmpq(-k-3,5) for k in range(dy+2)]
    V=[[psi(P,K,T,x,y) for y in ys] for x in xs]
    Vx=flint.fmpq_mat([[x**i for i in range(dx+1)] for x in xs[:-1]]).inv(); Vy=flint.fmpq_mat([[y**j for j in range(dy+1)] for y in ys[:-1]]).inv()
    C=Vx*flint.fmpq_mat([r[:-1] for r in V[:-1]])*Vy.transpose()
    c=[[F(int(C[i,j].p),int(C[i,j].q)) for j in range(dy+1)] for i in range(dx+1)]
    # one extra point in each variable checks the degree bound
    for xi,row in zip(xs,V):
        for yj,val in zip(ys,row):
            X,Y=F(int(xi.p),int(xi.q)),F(int(yj.p),int(yj.q))
            assert sum(c[i][j]*X**i*Y**j for i in range(dx+1) for j in range(dy+1))==F(int(val.p),int(val.q))
    return c,dx,dy
def hom(c,dx,dy,d,t,dp,tp):
    return sum(c[i][j]*d**i*t**(dx-i)*dp**j*tp**(dy-j) for i in range(dx+1) for j in range(dy+1) if c[i][j])
tabs={}
for rho in range(b):
    T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
    tabs[rho]=(fit(PD,KD,T),fit(PD,KD1,T),fit(PZ,KZ,TZ),fit(PZ,KZ1,TZ))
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
def digits(m):
    d=[]
    while m: d.append(m%b); m//=b
    return d[::-1]
def conj(m):
    if m==0: return True
    d=digits(m)
    if b==6: return d[0]==1 or m in (2,4,13)          # 2, 4, 21 in base 6
    if b==7:
        if d[0] in (1,2): return True
        if d==[3]: return True
        if d[0]==3 and d[1] in (1,3): return all(e==3 for e in d[2:])
        return d[0]==5 and all(e==3 for e in d[1:])
    if 1<=d[0]<=b-5 or any(4<=e<=b-5 for e in d): return True
    if d[0] not in (b-4,b-2) or any(e not in (1,3,b-4,b-2) for e in d): return False
    for i in range(1,len(d)):
        if d[i]==1 and d[i-1]!=b-4: return False
        if d[i]==b-2 and d[i-1]!=3: return False
    return True
bad=[n for n in range(1,N+1) if (HS[n][0]==0)!=conj(n-1)]
th=[abs(HS[n][0]/HS[n][1]) for n in range(1,N+1) if HS[n][1]!=0 and HS[n][0]!=0]
neg=sum(1 for n in range(1,N+1) if HS[n][1]!=0 and HS[n][0]/HS[n][1]<0)
print('b=%d a=%d n<=%d: %d zeros, %d disagreements with the conjecture; theta<0 for %d n; min|theta|=%.3g'%(b,a,N,sum(1 for n in HS if HS[n][0]==0),len(bad),neg,float(min(th))),flush=True)
