# windows not covered by the 14 F2 codings: test P_W mod 2 via random points of GF(2^16)
import sys; sys.path.insert(0,'.')
from h import seq
import numpy as np, random
from flint import nmod_mat
from multiprocessing import Pool
a=seq(1<<15); A=bytes(a)
POLY=0x1100B  # x^16+x^12+x^3+x+1 primitive
EXP=np.zeros(2*65535,dtype=np.int64); LOG=np.zeros(65536,dtype=np.int64)
x=1
for i in range(65535):
    EXP[i]=x; LOG[x]=i; x<<=1
    if x&0x10000: x^=POLY
EXP[65535:]=EXP[:65535]
assert len(set(EXP[:65535].tolist()))==65535
def mul(u,v):  # arrays
    r=EXP[(LOG[u]+LOG[v])%65535]; return np.where((u==0)|(v==0),0,r)
def rank_gf(Mx):
    M=Mx.copy(); n=M.shape[0]; r=0
    for c in range(n):
        piv=np.nonzero(M[r:,c])[0]
        if len(piv)==0: return False
        pr=r+piv[0]; M[[r,pr]]=M[[pr,r]]
        inv=EXP[(65535-LOG[M[r,c]])%65535]
        M[r]=mul(M[r],np.full(n,inv))
        col=M[r+1:,c].copy()
        nz=np.nonzero(col)[0]
        if len(nz):
            M[r+1+nz]^=mul(col[nz][:,None]*np.ones((1,n),dtype=np.int64),np.broadcast_to(M[r],(len(nz),n)))
        r+=1
    return True
def covered2(n,f):
    for c in range(1,15):
        if nmod_mat(n,n,[(c>>(f[i+j]-1))&1 for i in range(n) for j in range(n)],2).rank()==n: return True
    return False
def row(n):
    L=2*n-1; seen={}
    for k in range(len(A)-L):
        f=A[k:k+L]
        if f not in seen: seen[f]=k
    out=[]
    rng=random.Random(n)
    for f,k in seen.items():
        if covered2(n,f): continue
        ok=False
        for _ in range(3):
            tau=[0]+[rng.randrange(1,65536) for _ in range(4)]
            Mx=np.array([[tau[f[i+j]] for j in range(n)] for i in range(n)],dtype=np.int64)
            if rank_gf(Mx): ok=True;break
        out.append((k,ok))
    return n,out
if __name__=='__main__':
    for n,out in Pool(44).imap(row,range(1,257)):
        bad=[k for k,ok in out if not ok]; good=[k for k,ok in out if ok]
        if out: print(n,'F2-uncovered',len(out),'covered by GF(2^16):',good[:8],'char-2 dead (P_W even):',bad,flush=True)
