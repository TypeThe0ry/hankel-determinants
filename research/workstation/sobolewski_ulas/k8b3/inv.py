import sys
from flint import fmpz_mat, fmpq
b=int(sys.argv[1]); J=int(sys.argv[2]); Q=int(sys.argv[3]); c=b-1
def s(x):
    t=0
    while x: t+=x%b; x//=b
    return t
def nu(x):
    k=0
    while x%b==0: x//=b; k+=1
    return k
def inD(x):
    while x:
        if x%b not in (0,b-1): return False
        x//=b
    return True
def DS(f,n):
    if n==0: return 1,0
    A=fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
    B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
    return A.det(),-B.det()
def bord(f,n): return fmpz_mat(n+1,n+1,[(f(i,j) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det()
for j in range(0,J+1):
    W=lambda i,jj,j=j:1+nu(i+jj+j+1); H=lambda i,jj,j=j:s(i+jj+j+1)
    stats=dict(all4=0,rneg=0,omneg=0,signbad=0); ex=[]
    for q in range(1,Q):
        d,S=DS(W,q); e,eS=DS(W,q+1); hB,TB=DS(H,q); hA,TA=DS(H,q+1)
        if not(d and e and TA and TB): continue
        stats['all4']+=1
        G=bord(W,q); gm=bord(H,q)
        dl=fmpq(e,d); r=fmpq(TA,c*e*TB)*d; om=fmpq(G,d)*gm*TB
        if r>=0: stats['rneg']+=1; ex.append(('r>=0',q))
        if om<0: stats['omneg']+=1; ex.append(('om<0',q))
        if (r+1)*dl>=0: stats['signbad']+=1; ex.append(('(r+1)d>=0',q,float(r)))
    print('b',b,'pair (H^(%d),W^(%d))'%(j+1,j),stats,ex[:8])
