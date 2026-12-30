from flint import fmpz_mat, fmpq
import sys
sys.setrecursionlimit(10000)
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
def Q(M,sh=1):
    H=fmpz_mat(M,M,[s(i+j+sh) for i in range(M) for j in range(M)])
    X=sol(H,[[1]*M,[1 if i==0 else 0 for i in range(M)],[1 if i==1 else 0 for i in range(M)]],M)
    return dict(P=sum(X[i,0] for i in range(M)),ps=X[0,0],pp=X[1,0],x=X[0,1],y=X[1,1],z=X[1,2],h=H.det())
def Wd(q):
    W=fmpz_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)])
    Y=sol(W,[[1 if i==0 else 0 for i in range(q)],[1]*q],q)
    return dict(al=Y[0,1] if False else sum(Y[i,0] for i in range(q)), be=Y[0,0], si=sum(Y[i,1] for i in range(q)))
for p in [0,2,6,8,18,20]:
    for fam,N,q in (('A',9*p+2,3*p+1),('B',9*p+7,3*p+2)):
        if N<3: continue
        A=Q(N); m=A['x']*A['z']-A['y']**2
        Wq=Wd(q); k=Wq['al']/c; g=Wq['be']/c
        B=Q(N-1,3) if False else None
        print(fam,p,N,'m=',m,' k=',k,' g=',g,' g/k^2=',g/k**2,' chibar=',A['x'],' phibar=',A['P'],' m/chibar=',m/A['x'])
print('----')
for p in [2,6,8,18,20,24,26]:
    for fam,N,q,Nb in (('A',9*p+2,3*p+1,9*p+3),('B',9*p+7,3*p+2,9*p+6)):
        A=Q(N); m=A['x']*A['z']-A['y']**2
        Wq=Wd(q); k=Wq['al']/c; g=Wq['be']/c
        phi=Q(Nb)['P']; P=A['P']; d=phi-P; lam=k*P-A['ps']; T=lam**2/d
        f=lambda v: '%.6f'%float(v)
        print(fam,p,'P',f(P),'T/k2',f(T/k**2),'g/k2',f(g/k**2),'lam/k',f(lam/k),'(g-T)/k2',f((g-T)/k**2),'gT-(g-2kl)^2 /k4',f((g*T-(g-2*k*lam)**2)/k**4),'m/k^2',f(m/k**2), 'chibar/k2', f(A['x']/k**2))
