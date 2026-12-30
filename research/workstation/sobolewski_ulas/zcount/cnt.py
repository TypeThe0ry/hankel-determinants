import sys
from fractions import Fraction as F
L=int(sys.argv[1]); tval=int(sys.argv[2])  # t = -1 (rational root of unity)
t=F(tval)
gam=lambda l: F(2)**(l-1)/(t**l-F(2)**l)
V=[None]
for r in range(1,L+1): V.append(gam(1) if r==1 else t*V[-1]+gam(r))
tp=[t**q for q in range(L+1)]
cnt=[0]*(L+1)
sys.setrecursionlimit(10000)
def dfs(q,S):
    # compositions with total length q so far, partial sum S
    if q>0 and S==0: cnt[q]+=1
    for r in range(1,L-q+1):
        dfs(q+r,S+tp[q]*V[r])
dfs(0,F(0))
acc=0
for q in range(1,L+1):
    acc+=cnt[q]; print(q,cnt[q],acc,flush=True)
