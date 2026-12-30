import sys; sys.path.insert(0,'.')
from h import seq
import numpy as np
from flint import nmod_mat
N=3000
a=np.array(seq(N),dtype=np.int64)
X=(a&1); E2=(a==2).astype(np.int64)
def mul(f,g): return np.convolve(f,g)[:N]&1
def pw(f,e):
    r=np.zeros(N,dtype=np.int64); r[0]=1
    for _ in range(e): r=mul(r,f)
    return r
def dep(gens,D):
    # find c_i (deg<=D) with sum c_i g_i = O(z^N); columns: z^d*g_i
    cols=[]
    for g in gens:
        for d in range(D+1):
            c=np.zeros(N,dtype=np.int64); c[d:]=g[:N-d]; cols.append(c)
    M=nmod_mat(N,len(cols),[int(x) for x in np.array(cols).T.reshape(-1)],2)
    return len(cols)-M.rank()
one=np.zeros(N,dtype=np.int64); one[0]=1
for name,f in [('X',X),('E2',E2)]:
    P={e:pw(f,e) for e in range(0,10)}
    D=150
    print(name,'deg test: nullity of {1..f^d}, D=%d:'%D,[ (d,dep([P[e] for e in range(d+1)],D)) for d in range(1,9)])
    print(name,'hyperquadratic s=1 {1,f,f2,f3}:',dep([P[0],P[1],P[2],P[3]],D),' s=2 {1,f,f4,f5}:',dep([P[0],P[1],P[4],P[5]],D),' s=3 {1,f,f8,f9}:',dep([P[0],P[1],P[8],P[9]],D))
    print(name,'additive {1,f,f2,f4}:',dep([P[0],P[1],P[2],P[4]],D),' {1,f,f2,f4,f8}:',dep([P[0],P[1],P[2],P[4],P[8]],D))
