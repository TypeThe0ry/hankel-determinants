import numpy as np, sys
V=np.load('v2wall.npy').astype(np.int64)  # V[n][k], n=1..256, k<6600
print('shape',V.shape,'zeros',(V[1:]==-1).sum(),'max',V.max(), 'at',np.unravel_index(V.argmax(),V.shape))
from flint import fmpq_mat
def kernel_elems(depth, NS=8, KS=200):
    # elements: (a, s, r) -> array [V[2^a n + s, 2^a i + r]] for n=1..NS, i=0..KS-1
    out=[]
    for a in range(depth+1):
        q=1<<a
        for s in range(q):
            for r in range(q):
                out.append(np.array([[V[q*n+s, q*i+r] for i in range(KS)] for n in range(1,NS+1)]).ravel())
    return out
import itertools
P=2147483647
from flint import nmod_mat
for d in range(0,6):
    E=kernel_elems(d, NS=7 if d==5 else 8, KS=200)
    M=nmod_mat(len(E),len(E[0]),[int(x)%P for e in E for x in e],P)
    print('depth',d,'#elements',len(E),'rank',M.rank(),flush=True)
