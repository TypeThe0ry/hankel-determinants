import sys, random, itertools
from flint import fmpz_mat, fmpq_mat, fmpq
sys.argv, args = sys.argv[:3], sys.argv[3:]
from zred import Zmat, wadjw, dS, b, a
q,DEG=int(args[0]),int(args[1]); rhos=[int(x) for x in args[2].split(',')]
def inv(W):
    Dq=fmpz_mat(q,q,[W[i][j] for i in range(q) for j in range(q)])
    D1=fmpz_mat(q+1,q+1,[W[i][j] for i in range(q+1) for j in range(q+1)])
    d0,t0=dS(Dq); d1,t1=dS(D1); return [d0,t0,d1,t1]
names=['d0','t0','d1','t1']
mons=[m for kk in range(DEG+1) for m in itertools.combinations_with_replacement(range(4),kk)]
random.seed(2); samples=[]
for _ in range(len(mons)+40):
    W=[[0]*(q+1) for _ in range(q+1)]
    for i in range(q+1):
        for j in range(i,q+1): W[i][j]=W[j][i]=random.randint(-6,6)
    samples.append(W)
def fit(vals,Is):
    rows=[[eval_m(m,I) for m in mons] for I in Is]
    nc=len(mons); Aug=fmpq_mat(len(rows),nc+1,[fmpq(x) for r,h in zip(rows,vals) for x in r+[h]])
    R,rk=Aug.rref(); X=[0]*nc
    for i in range(rk):
        piv=next(j for j in range(nc+1) if R[i,j]!=0)
        if piv==nc: return None
        X[piv]=R[i,nc]
    if any(sum(X[j]*rows[i][j] for j in range(nc))!=vals[i] for i in range(len(rows))): return None
    return ' + '.join('%s*%s'%(X[i],'*'.join(names[kk] for kk in mons[i]) or '1') for i in range(nc) if X[i]!=0)
def eval_m(m,I):
    p=1
    for kk in m: p*=I[kk]
    return p
Is=[inv(W) for W in samples]
for rho in rhos:
    dz=[];wz=[]
    for W in samples:
        Z,w=Zmat(W,q,rho); dz.append(Z.det()); wz.append(wadjw(Z,w))
    print('rho',rho,'detZ =',fit(dz,Is)); print('rho',rho,'wadjw =',fit(wz,Is))
