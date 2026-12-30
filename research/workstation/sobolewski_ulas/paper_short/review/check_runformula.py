import random, sys
from flint import nmod_mat, nmod
from common import *
p=(1<<61)-1
def HG(n,w):
    s=[popcount_weights_s(m,w,p) for m in range(2*n+1)]
    H=nmod_mat(n,n,[s[i+j] for i in range(n) for j in range(n)],p).det()
    d=[(s[m+1]-s[m])%p for m in range(2*n)]
    G=nmod_mat(n,n,[ (d[i+j] if j<n-1 else 1) for i in range(n) for j in range(n)],p).det()
    return int(H),int(G)
inv=lambda x: pow(x%p,p-2,p)
def runformula(n,w):
    D=data(n); K=D['K']; r=D['r']
    assert D['last']==1 or True
    u=[ (w[k+r[k]]-pow(2,r[k],p)*w[k])*inv(pow(2,r[k]-1,p))%p for k in range(K+1)]
    C=1
    for (e,x) in D['c']: C=C*e*pow(2,x,p)%p if x>=0 else C*e*inv(pow(2,-x,p))%p
    G=C
    for k in range(K+1): G=G*pow(u[k],D['E'][k],p)%p
    S=0
    for k in range(K+1):
        term=w[k]*w[k]%p*pow(u[k],D['E'][k]-1,p)%p
        for i in range(K+1):
            if i!=k: term=term*pow(u[i],D['E'][i],p)%p
        S=(S+term)%p
    H=(-1)**n*C*S%p
    return H,G
random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
NMAX=int(sys.argv[1])
bad=0
# sanity on data claims
for n in range(2,NMAX+1):
    D=data(n)
    assert D['nk'][0]==2 and D['last']==1, n
    for k in range(D['K']+1):
        nk=D['nk'][k]; assert 2**k<nk<=2**(k+1)
        if k>=1: assert (D['typ'][k]=='a')==(nk<=3*2**(k-1))
        assert D['E'][k]>=1
        if D['typ'][k]=='b': assert D['c'][k][1]>=0
for n in range(2,NMAX+1):
    K=(n-1).bit_length()-1
    w=[random.randrange(p) for _ in range(K+3)]
    if HG(n,w)!=runformula(n,w): bad+=1; print("MISMATCH",n)
print("run formula checked n=2..",NMAX,"mismatches",bad)
# Theorem 3 (SU 4.2) as stated
bad=0
for n in range(5,min(NMAX,400)+1):
    K=(n-1).bit_length()-1
    w=[random.randrange(p) for _ in range(K+3)]
    u=(w[K+1]-2*w[K])%p
    H,G=HG(n,w)
    if n<=3*2**(K-1):
        m=2**(K+1)-n+1; e=2*n-2**(K+1)-1
        Hm,Gm=HG(m,w)
        ok = H==((-1)**(n+1)*pow(u,e,p)*Hm + w[K]**2*pow(u,e-1,p)*Gm)%p and G==((-1)**n*pow(u,e,p)*Gm)%p
    else:
        m=n-2**K; b=2*n-3*2**K-1
        w2=list(w); w2[K]=w[K+1]*inv(2)%p
        Hm,Gm=HG(m,w2)
        ok = H==(pow(2,b,p)*pow(u,2**K,p)*Hm + (-1)**n*pow(2,b,p)*w[K]**2*pow(u,2**K-1,p)*Gm)%p and G==(pow(2,b,p)*pow(u,2**K,p)*Gm)%p
    if not ok: bad+=1; print("Thm3 fail",n)
print("Thm3 checked n=5..",min(NMAX,400),"fails",bad)
