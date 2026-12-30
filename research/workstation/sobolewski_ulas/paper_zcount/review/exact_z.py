# exact zero counts of U_c(zeta_d) by size M<=Mmax, DFS over compositions with exact Q(zeta) arithmetic
import sys; sys.path.insert(0,'.')
from qz import *
d=int(sys.argv[1]); Mmax=int(sys.argv[2]); z=zeta(d)
Vs=[None]+[V(r,z) for r in range(1,Mmax+1)]; zp=[z**q for q in range(Mmax+1)]
cnt=[0]*(Mmax+1)
def dfs(q,S):
    for r in range(1,Mmax-q+1):
        T=S+zp[q]*Vs[r]
        if T.iszero(): cnt[q+r]+=1
        dfs(q+r,T)
dfs(0,K(d,0))
acc=0
for M in range(1,Mmax+1): acc+=cnt[M]; print(M,cnt[M],acc)
