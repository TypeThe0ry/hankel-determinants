import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
a=seq(1<<15); A=bytes(a)
CODS=[c for c in range(1,15)]  # bitmask over letters 1..4
def row(n):
    L=2*n-1; seen={}
    for k in range(len(A)-L):
        f=A[k:k+L]
        if f not in seen: seen[f]=k
    unc=[]; first={}
    for f,k in seen.items():
        hit=None
        for c in CODS:
            if nmod_mat(n,n,[(c>>(f[i+j]-1))&1 for i in range(n) for j in range(n)],2).rank()==n: hit=c; break
        if hit is None: unc.append(k)
        else: first[hit]=first.get(hit,0)+1
    return n,len(seen),unc,first
if __name__=='__main__':
    tot={}
    for n,c,unc,first in Pool(44).imap(row,range(1,257)):
        for x,y in first.items(): tot[x]=tot.get(x,0)+y
        if unc: print(n,'windows',c,'uncovered by all 14 F2 codings:',len(unc),unc[:10],flush=True)
    print('first-hit histogram',sorted(tot.items()))
