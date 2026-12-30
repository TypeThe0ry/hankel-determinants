import random
from flint import fmpq, fmpq_mat
random.seed(1)
def s(m,w):
    r=fmpq(0);j=0
    while m: 
        if m&1: r+=w[j]
        m>>=1;j+=1
    return r
def H(n,w): return fmpq_mat(n,n,[s(i+j,w) for i in range(n) for j in range(n)]).det()
def G(n,w): return fmpq_mat(n,n,[ (s(i+j+1,w)-s(i+j,w)) if j<n-1 else fmpq(1) for i in range(n) for j in range(n)]).det()
def data(n):
    N=n-1;K=N.bit_length()-1;b=[(N>>k)&1 for k in range(K+1)]
    r=[0]*(K+1)
    for k in range(K+1):
        j=k
        while j+1<=K and b[j+1]==b[k]: j+=1
        r[k]=j-k+1
    nk={K:n};E={};c={}
    for k in range(K,-1,-1):
        typeb=(k==0 or b[k-1]==b[k]); x=nk[k]
        if typeb:
            E[k]=2**k; eps=-1 if x in(2,4) else 1; e=2*x-3*2**k-1
            c[k]=eps*(fmpq(2)**e)
            if k: nk[k-1]=x-2**k
        else:
            E[k]=2*x-2**(k+1)-1; c[k]=fmpq((-1)**x)
            nk[k-1]=2**(k+1)-x+1
    return K,r,E,c,nk
bad=0
for n in list(range(2,70))+[random.randrange(70,140) for _ in range(6)]:
    K,r,E,c,nk=data(n)
    w=[fmpq(random.randint(-50,50),random.randint(1,9)) for _ in range(K+2)]
    u=[(w[k+r[k]]-2**r[k]*w[k])/2**(r[k]-1) for k in range(K+1)]
    if any(x==0 for x in u): continue
    pc=1;pu=1
    for k in range(K+1): pc*=c[k]; pu*=u[k]**E[k]
    g=pc*pu
    h=(-1)**n*pc*sum(w[k]**2*u[k]**(E[k]-1)*fmpq_mat(1,1,[pu/u[k]**E[k]])[0,0] for k in range(K+1))
    ok=(G(n,w)==g and H(n,w)==h)
    # quotient form vs U(n,t): t generic rational
    t=fmpq(3,5); wt=[t**j for j in range(K+2)]
    U=sum(t**k*fmpq(2)**(r[k]-1)/(t**r[k]-2**r[k]) for k in range(K+1))
    ok2=(H(n,wt)==(-1)**n*G(n,wt)*U)
    if not(ok and ok2): bad+=1; print('FAIL',n,ok,ok2)
    assert min(E.values())>=1 and all(2**k<nk[k]<=2**(k+1) for k in nk if k>=0)
print('done bad=',bad)
bad=0
for n in range(5,60):
    K=(n-1).bit_length()-1
    w=[fmpq(random.randint(-50,50),random.randint(1,9)) for _ in range(K+2)]
    u=w[K+1]-2*w[K]
    if n<=3*2**(K-1):
        m=2**(K+1)-n+1;e=2*n-2**(K+1)-1
        ok=H(n,w)==(-1)**(n+1)*u**e*H(m,w)+w[K]**2*u**(e-1)*G(m,w) and G(n,w)==(-1)**n*u**e*G(m,w)
    else:
        m=n-2**K;bb=2*n-3*2**K-1;w2=list(w);w2[K]=w[K+1]/2
        ok=H(n,w)==2**bb*u**(2**K)*H(m,w2)+(-1)**n*2**bb*w[K]**2*u**(2**K-1)*G(m,w2) and G(n,w)==2**bb*u**(2**K)*G(m,w2)
    assert 2**(K-1)<m<=2**K
    if not ok: bad+=1;print('SU FAIL',n)
print('SU bad',bad)
