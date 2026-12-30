import sys, random, itertools
from flint import fmpz_mat, fmpq_mat, fmpq
b,a,q,DEG=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
rhos=[int(x) for x in sys.argv[5].split(',')]
def e(s):  # constant part of d(bm+s), s in 0..2b-2 (s>=b means argument m+1, constant)
    t=s%b if s!=b-1 else None
    if s==b-1: return -(1 if a==b-1 else 0)
    return (1 if t==a-1 else 0)-(1 if t==a else 0)
def dtau(M):
    n=M.nrows()
    if n==0: return 1,0
    D=M.det(); U=fmpz_mat(n,n,[1]*(n*n)); return D,(M+U).det()-D
def build(W,qq,rho):
    n=b*qq+rho; cls=lambda i:(i//b,i%b)
    E=[]
    for i in range(n):
        for j in range(n):
            i1,r=cls(i); j1,r2=cls(j); s=r+r2
            E.append((W[i1][j1] if s==b-1 else 0)+e(s))
    return fmpz_mat(n,n,E)
def inv(W):
    Dq=fmpz_mat(q,q,[W[i][j] for i in range(q) for j in range(q)])
    D1=fmpz_mat(q+1,q+1,[W[i][j] for i in range(q+1) for j in range(q+1)])
    G=fmpz_mat(q+1,q+1,[W[i][j] if j<q else 1 for i in range(q+1) for j in range(q+1)]).det()
    d0,t0=dtau(Dq); d1,t1=dtau(D1)
    return [d0,t0,d1,t1,G]
names=['d0','t0','d1','t1','G']
mons=[m for k in range(DEG+1) for m in itertools.combinations_with_replacement(range(5),k)]
random.seed(1)
samples=[]
for _ in range(len(mons)+40):
    W=[[0]*(q+1) for _ in range(q+1)]
    for i in range(q+1):
        for j in range(i,q+1): W[i][j]=W[j][i]=random.randint(-6,6)
    samples.append(W)
for rho in rhos:
  for which in (0,1):
    rows=[];rhs=[]
    for W in samples:
        I=inv(W); v=dtau(build(W,q,rho))[which]
        row=[]
        for m in mons:
            p=1
            for k in m: p*=I[k]
            row.append(p)
        rows.append(row); rhs.append(v)
    A=fmpq_mat(len(rows),len(mons),[fmpq(x) for r in rows for x in r]); B=fmpq_mat(len(rows),1,[fmpq(x) for x in rhs])
    # solve least squares exactly via normal equations
    nc=len(mons); Aug=fmpq_mat(len(rows),nc+1,[fmpq(x) for r,h in zip(rows,rhs) for x in r+[h]])
    R,rk=Aug.rref()
    X=fmpq_mat(nc,1,[0]*nc); ok=True
    for i in range(rk):
        piv=next(j for j in range(nc+1) if R[i,j]!=0)
        if piv==nc: ok=False; break
        X[piv,0]=R[i,nc]
    ok=ok and (A*X==B)
    terms=['%s*%s'%(X[i,0],'*'.join(names[k] for k in mons[i]) or '1') for i in range(len(mons)) if X[i,0]!=0]
    print('rho',rho,['delta','tau'][which],'fit' if ok else 'NOFIT',' + '.join(terms) if ok else '')
