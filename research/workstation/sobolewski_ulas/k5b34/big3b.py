import sys,time
from flint import fmpz_mat, fmpq
b=3;c=2
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def w(m):
    k=1
    while m%b==0: m//=b;k+=1
    return k
def sol(A,cols,n):
    E=fmpz_mat(n,len(cols),[cols[j][i] for i in range(n) for j in range(len(cols))])
    return A.solve(E)
def Q(M):
    H=fmpz_mat(M,M,[s(i+j+1) for i in range(M) for j in range(M)])
    X=sol(H,[[1]*M,[1 if i==0 else 0 for i in range(M)],[1 if i==1 else 0 for i in range(M)]],M)
    P=sum(X[i,0] for i in range(M)); return P,X[0,0],X[1,0],X[0,1],X[1,1],X[1,2]
for q in map(int,sys.argv[1:]):
    N=3*q
    W=fmpz_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)])
    Y=sol(W,[[1 if i==0 else 0 for i in range(q)]],q)
    k=sum(Y[i,0] for i in range(q))/c; g=Y[0,0]/c
    phi=Q(N)[0]
    for M in (N-1,N+1):
        P,ps,pp,x,y,z=Q(M); d=phi-P; lam=k*P-ps; m=x*z-y*y
        F=(-k*k*lam**2*(P+d)-d*g*g+g*(lam**2+4*d*k*lam-3*P*d*k*k))/d
        assert F==m
        f=lambda v:'%.4g'%float(v)
        print(q,M,'m',f(m),'g',f(g),'lam',f(lam),'k',f(k),'P',f(P),'d',f(d),'m/dg2',f(m/(d*g*g)),'lam/(kP)',f(lam/(k*P)) if P else '-', 'g/k^2',f(g/k**2),flush=True)
