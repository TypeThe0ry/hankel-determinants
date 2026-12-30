# independent reviewer code
from fractions import Fraction as F
def bits(N):  # list b_0..b_K
    return [int(c) for c in bin(N)[2:][::-1]]
def runpos(N):
    b=bits(N); K=len(b)-1; r=[0]*(K+1)
    for k in range(K,-1,-1):
        r[k]=1 if k==K or b[k+1]!=b[k] else r[k+1]+1
    return r
def data(n):
    N=n-1; b=bits(N); K=len(b)-1; r=runpos(N)
    nk=[0]*(K+1); E=[0]*(K+1); c=[0]*(K+1); typ=['']*(K+1)
    cur=n
    for k in range(K,-1,-1):
        nk[k]=cur
        tb = (k==0 or b[k-1]==b[k])
        typ[k]='b' if tb else 'a'
        if tb:
            E[k]=2**k; eps=-1 if cur in (2,4) else 1
            ex=2*cur-3*2**k-1
            c[k]=(eps, ex)  # eps*2^ex
            cur=cur-2**k
        else:
            E[k]=2*cur-2**(k+1)-1; c[k]=((-1)**cur,0); cur=2**(k+1)-cur+1
    return dict(K=K,r=r,nk=nk,E=E,c=c,typ=typ,last=cur)
def popcount_weights_s(m,w,mod=None):
    s=0;j=0
    while m:
        if m&1: s+=w[j]
        m>>=1;j+=1
    return s%mod if mod else s
