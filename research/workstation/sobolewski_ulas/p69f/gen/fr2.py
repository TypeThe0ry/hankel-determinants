# tables of Theorem red via Lemma eval (first formula) + exact interpolation; then recursions. usage: fastrec.py b a N
import sys, flint
from fractions import Fraction as F
sys.path.insert(0,'/data/projects/math/sobolewski_ulas/paper_digits/supplement')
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
