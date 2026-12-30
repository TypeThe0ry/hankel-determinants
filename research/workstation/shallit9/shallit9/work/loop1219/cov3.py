import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
from itertools import product
a=seq(1<<15); A=bytes(a)
C2=[(2,tuple((c>>i)&1 for i in range(4))) for c in range(1,15)]
C3=[]
for t in product(range(3),repeat=4):
    if len(set(t))>1 and next(x for x in t if x)==1: C3.append((3,t))
CODS=C2+C3
def row(n):
    L=2*n-1; seen={}
    for k in range(len(A)-L):
        f=A[k:k+L]
        if f not in seen: seen[f]=k
    unc=[]; u2=0
    for f,k in seen.items():
        ok2=False; ok=False
        for p,t in CODS:
            if nmod_mat(n,n,[t[f[i+j]-1] for i in range(n) for j in range(n)],p).rank()==n:
                ok=True; ok2=(p==2); break
        if not ok: unc.append(k)
    return n,len(seen),unc
if __name__=='__main__':
    for n,c,unc in Pool(44).imap(row,range(1,257)):
        if unc: print(n,'uncovered by 14 F2 + %d F3 codings:'%len(C3),len(unc),unc[:10],flush=True)
    print('done; F3 codings',len(C3))
