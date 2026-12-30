import sys; sys.path.insert(0,'.')
from h import seq
import itertools
a=seq(1<<14)
def bm_profile(s,p):
    # Berlekamp-Massey over F_p, return list of L after each step
    C=[1];B=[1];L=0;m=1;b=1;prof=[]
    for n in range(len(s)):
        d=s[n]
        for i in range(1,L+1):
            if i<len(C): d=(d+C[i]*s[n-i])%p
        d%=p
        if d==0: m+=1
        else:
            coef=d*pow(b,p-2,p)%p
            T=C[:]
            if len(C)<len(B)+m: C=C+[0]*(len(B)+m-len(C))
            for i in range(len(B)): C[i+m]=(C[i+m]-coef*B[i])%p
            if 2*L<=n: L=n+1-L;B=T;b=d;m=1
            else: m+=1
        prof.append(L)
    return prof
N=1200
for p in (2,3,5):
    worst=(0,None)
    codings=[c for c in itertools.product(range(p),repeat=4) if len(set(c))>1] if p==2 else [(1,2,0,1),(1,2,3%p,4%p)]
    for c in codings:
        for k in list(range(0,64))+[189,317,1000,1001,2731]:
            s=[c[x-1] for x in a[k:k+N]]
            prof=bm_profile(s,p)
            vals=sorted(set(prof))  # normal orders
            for u,v in zip(vals,vals[1:]):
                if u>=16 and v<=N//2-1:
                    if v/u>worst[0]: worst=(v/u,(c,k,u,v))
    print(p,'max ratio next/prev normal order (prev>=16):',worst,flush=True)
