from su import *
from loc import Aset
def runs_r(N):
    K=N.bit_length()-1; b=[(N>>i)&1 for i in range(K+1)]; r=[0]*(K+1); c=0
    for k in range(K,-1,-1):
        c = c+1 if (k<K and b[k]==b[k+1]) else 1
        r[k]=c
    return r,b
def formula(n):
    N=n-1; r,b=runs_r(N); K=len(r)-1
    # E_k
    E=[]; 
    # compute n_k along path
    nk=n; 
    us=[]; 
    tot_num=None
    for k in range(K,-1,-1):
        typ='b' if (k==0 or b[k-1]==b[k]) else 'a'
        e = 2**k if typ=='b' else 2*nk-2**(k+1)-1
        u = T**k*(T**r[k]-fmpq(2)**r[k])*fmpq(1,2**(r[k]-1))
        us.append((k,u,e))
        nk = nk-2**k if typ=='b' else 2**(k+1)-nk+1
    s=fmpq_poly([0])
    for (k,u,e) in us:
        term=T**(2*k)*u**(e-1)
        for (k2,u2,e2) in us:
            if k2!=k: term=term*u2**e2
        s=s+term
    return s
ok=True
for n in range(2,41):
    h=direct(n,[T**i for i in range(8)])[0]; f=formula(n)
    # proportional by nonzero constant?
    if f==0 or h==0: ok&=(f==h); continue
    q=h.leading_coefficient()/f.leading_coefficient()
    if f*q!=h: ok=False; print('FAIL',n)
print('formula (**) matches direct up to constant, n<=40:',ok)
def nonzero_pred(n,d):
    N=n-1; r,b=runs_r(N)
    # run lengths from top
    L=[]; 
    for k in range(len(r)-1,-1,-1):
        if r[k]==1: L.append(1)
        else: L[-1]+=1
    big=[i for i,l in enumerate(L) if l>=d]
    if not big: return True
    return len(big)==1 and L[big[0]]==d and big[0]>=len(L)-2
for d in range(2,13):
    N=1<<18; A=Aset(d,N)
    bad=[n for n in range(2,N+1) if nonzero_pred(n,d)==(n in A)]
    print(d,'run criterion vs A_d up to 2^18: mismatches',len(bad),bad[:10])
