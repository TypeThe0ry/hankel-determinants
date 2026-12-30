import sys; sys.path.insert(0,'.')
from h import *
import numpy as np, collections, pickle
from multiprocessing import Pool
NMAX=120; K=9000
a=seq(1<<15); x=[c&1 for c in a]
def bm_normals(bits):
    C=1;B=1;L=0;m=1;Sv=0;out=[0]
    for n,b in enumerate(bits):
        Sv=(Sv<<1)|b
        d=bin(C & Sv).count('1')&1
        if d==0: m+=1
        elif 2*L<=n:
            T=C; C^=B<<m; L=n+1-L; B=T; m=1; out.append(L)
        else:
            C^=B<<m; m+=1
    return out
def col(k):
    return k,[n for n in bm_normals(x[k:k+2*NMAX+40]) if n<=NMAX]
if __name__=='__main__':
    R=Pool(44).map(col,range(K),chunksize=50)
    # Z[n][m]=1 if H_n(k) even, m=k+n-1
    M=K+NMAX
    NZ=np.zeros((NMAX+2,M+2),dtype=np.int8)   # nonzero marker
    for k,ns in R:
        for n in ns:
            if n>=1: NZ[n][k+n-1]=1
    Z=1-NZ
    wins=[]
    for n in range(2,NMAX-45):
        for m in range(NMAX+2,K-2):   # region where all k=m-n+1 in range and >=0
            if Z[n][m] and not Z[n-1][m] and not Z[n][m-1] and not Z[n-1][m-1]:
                g=1
                while Z[n][m+g]: g+=1
                # verify square
                ok=all(Z[n+i][m+jj] for i in range(g) for jj in range(g)) if n+g<NMAX else None
                wins.append((n,m,g,ok))
    pickle.dump((wins,),open('win.pkl','wb'))
    print('windows found',len(wins),'all square:',all(w[3] for w in wins if w[3] is not None))
    hist=collections.Counter(w[2] for w in wins); print('side histogram',sorted(hist.items()))
    # square-type windows: centre core at n=p, m=k0+p-1 ; top n = p-v+1, left m = k0+p-1-(v-1), side 2v
    occ=[m0 for m0 in range(K) if a[m0]==2 and a[m0+1]==2]
    sq=set()
    for j in range(2,8):
        p=2**j; v={2:1,3:1,4:1,5:3,6:5,7:9}[j]
        for m0 in occ: sq.add((p-v+1, m0*p+p-v, 2*v))
    ns=[w for w in wins if (w[0],w[1],w[2]) not in sq]
    print('square-type',len(wins)-len(ns),'non-square',len(ns))
    hist2=collections.Counter(w[2] for w in ns); print('non-square side histogram',sorted(hist2.items()))
    big=sorted(ns,key=lambda w:-w[2])[:25]
    print('largest non-square (n_top,m_left,side): ',big)
    # max side vs n_top for non-square
    mx=collections.defaultdict(int)
    for n,m,g,ok in ns: mx[n]=max(mx[n],g)
    print('max non-square side by n_top:',sorted(mx.items()))
    # which window contains (11, m=199)
    print('containing (11,199):',[w for w in wins if w[0]<=11<w[0]+w[2] and w[1]<=199<w[1]+w[2]])
