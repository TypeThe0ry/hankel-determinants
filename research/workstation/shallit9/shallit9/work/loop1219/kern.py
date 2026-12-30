import sys; sys.path.insert(0,'.')
from h import seq
import numpy as np
from flint import nmod_mat
from multiprocessing import Pool
a=seq(1<<16)
CODE=tuple(int(c) for c in sys.argv[1]); NM=int(sys.argv[2]); KM=int(sys.argv[3])
x=[CODE[c-1] for c in a]
def normal_orders(k,N):
    s=x[k:k+2*N]
    C=[1];B=[1];L=0;m=1;out=set()
    for i in range(len(s)):
        d=s[i]
        for j in range(1,L+1): d^= C[j]&s[i-j]
        if d==0: m+=1; continue
        T=C[:]
        C=C+[0]*(len(B)+m-len(C)) if len(B)+m>len(C) else C
        for j in range(len(B)): C[j+m]^=B[j]
        if 2*L<=i:
            L=i+1-L; B=T; m=1; out.add(L)
        else: m+=1
    return out
def col(k):
    o=normal_orders(k,NM)
    return [1 if n in o else 0 for n in range(1,NM+1)]
if __name__=='__main__':
    # sanity vs direct rank
    for k in (0,5,17,100):
        o=col(k)
        for n in range(1,30):
            r=nmod_mat(n,n,[x[k+i+j] for i in range(n) for j in range(n)],2).rank()==n
            assert r==bool(o[n-1]),(k,n)
    with Pool(44) as P: cols=P.map(col,range(KM))
    H=np.array(cols,dtype=np.uint8).T  # H[n-1,k]
    # Lunnon coords Z[n,m], m=k+n-1
    Z=np.full((NM+1,KM+NM),2,dtype=np.uint8)
    for n in range(1,NM+1): Z[n,n-1:n-1+KM]=H[n-1]
    wn,wm=int(sys.argv[4]),int(sys.argv[5])
    for e in range(0,8):
        q=1<<e; S=set()
        for r in range(q):
            for s_ in range(q):
                ns=[q*i+r for i in range(1,wn+1)]; ms=[q*j+s_+ (NM) for j in range(wm)]
                if ns[-1]>NM or ms[-1]>=KM: continue
                S.add(Z[np.ix_(ns,ms)].tobytes())
        print('code',CODE,'e',e,'distinct kernel samples',len(S),'of',q*q,flush=True)
