import sys; sys.path.insert(0,'.')
from h import *
from multiprocessing import Pool
import collections, pickle
T=int(sys.argv[1]) if len(sys.argv)>1 else 0
a=[x+T for x in seq(1<<12)]
NM=50; K=1500
def row(n): return [int(hank(a,n,k).det()) for k in range(K)]
def v2(x):
    c=0
    while x%2==0: x//=2; c+=1
    return c
if __name__=='__main__':
    Hs=[[1]*K]+Pool(40).map(row,range(1,NM+1))
    bal=collections.Counter(); tot=0; ex=collections.Counter(); zeros=0; sgn=collections.Counter()
    for n in range(2,NM):
        for k in range(1,K-1):
            C=Hs[n][k]
            N_,S_,W,E=Hs[n-1][k+1],Hs[n+1][k-1],Hs[n][k-1],Hs[n][k+1]
            assert S_*N_==W*E-C*C
            if 0 in (N_,S_,W,E): continue
            tot+=1
            if C==0: zeros+=1
            sgn[(W*E>0, N_*S_>0)]+=1
            e1=v2(W)+v2(E); e2=v2(N_)+v2(S_)
            if e1==e2:
                oW,oE,oN,oS=[x>>v2(x) if x>0 else -((-x)>>v2(x)) for x in (W,E,N_,S_)]
                r=(oW*oE*oN*oS)%8   # ratio class mod 8 (units self-inverse mod 8)
                bal[r]+=1
                d=(2*v2(C)-e1) if C else 99
                ex[(e1%2,min(d,5),r)]+=1
    print('shift',T,'cells',tot,'zeros',zeros,'sign(WE>0,NS>0):',dict(sgn))
    print('balanced cells',sum(bal.values()),'ratio class mod 8:',dict(sorted(bal.items())))
    print('zero needs class 1 and d=99. by (e parity, 2v(H)-e, class):')
    for key in sorted(ex): print('  ',key,ex[key])
