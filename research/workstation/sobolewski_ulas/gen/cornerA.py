import sys
from flint import fmpq_mat
from fractions import Fraction as Fr
b=int(sys.argv[1]); c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    t=1
    while m%b==0: m//=b; t+=1
    return t
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
F=lambda x: Fr(int(x.p),int(x.q))
def gramW(n):
    if n==0: return (Fr(0),Fr(0),Fr(0))
    I=fmpq_mat(n,n,[w(i+j+1) for i in range(n) for j in range(n)]).inv()
    return (sum(F(I[i,j]) for i in range(n) for j in range(n)), sum(F(I[0,j]) for j in range(n)), F(I[0,0]))
for q in range(1,int(sys.argv[2])+1):
    if not inD(q): continue
    N=2*q+1; t=1
    def ent(i,j):
        ci,ii=(0,i) if i<=q else (1,i-q-1); cj,jj=(0,j) if j<=q else (1,j-q-1)
        if ci==0 and cj==0: return s(ii+jj)+t
        if ci==1 and cj==1: return c*w(ii+jj+1)
        return c-c*w(ii+jj+1)
    K=fmpq_mat(N,N,[ent(i,j) for i in range(N) for j in range(N)])
    if K.det()==0: print(q,'K singular'); continue
    I=K.inv()
    eh=[1]*(q+1)+[0]*q; g=[0]*N; g[0]=1; g[q+1]=-1
    Q=lambda x,y: sum(x[i]*F(I[i,j])*y[j] for i in range(N) for j in range(N) if x[i] and y[j])
    E,Fg,G=Q(eh,eh),Q(g,eh),Q(g,g)
    at=Fg/E; C0=G-Fg*Fg/E
    sq,aq,bq=gramW(q); s1,a1,b1=gramW(q+1); a=(a1-aq)/(s1-sq)
    print('q=%d: alpha~=%s C0=%s | a_q=%s alpha_q=%s alpha_q+1=%s beta_q=%s beta_q+1=%s sigma_q=%s sigma_q+1=%s 1/E=%s'%(q,at,C0,a,aq,a1,bq,b1,sq,s1,1/E))
