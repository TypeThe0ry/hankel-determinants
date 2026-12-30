import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
import random
a=seq(1<<15); A=bytes(a); P=(1<<61)-1
random.seed(20261220); TAUS=[[0]+[random.randrange(1,P) for _ in range(4)] for _ in range(2)]
def row(n):
    L=2*n-1; seen={}
    for k in range(len(A)-L):
        f=A[k:k+L]
        if f not in seen: seen[f]=k
    assert len(seen)==7*L-7 or n<3
    bad=[]
    for f,k in seen.items():
        ok=False
        for tau in TAUS:
            if nmod_mat(n,n,[tau[f[i+j]] for i in range(n) for j in range(n)],P).rank()==n: ok=True; break
        if not ok: bad.append(k)
    return n,len(seen),bad
if __name__=='__main__':
    tot=0
    for n,c,bad in Pool(44).imap(row,range(2,201)):
        tot+=c
        if bad or n%50==0: print(n,'windows',c,'identically-zero candidates (first occurrences k):',bad[:12],len(bad),flush=True)
    print('total windows',tot)
