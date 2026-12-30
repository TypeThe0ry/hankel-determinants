import sys
from flint import nmod_mat
p=(1<<61)-1
def cnt(n,b,a):
    c=0
    while n: c+=(n%b==a); n//=b
    return c
def iv(L):
    out=[]
    for n in L:
        if out and out[-1][1]==n-1: out[-1][1]=n
        else: out.append([n,n])
    return [x[0] if x[0]==x[1] else tuple(x) for x in out]
NM=int(sys.argv[1])
for b in range(3,9):
    for a in range(1,b):
        seq=[cnt(m,b,a) for m in range(2*NM+2)]
        sing=[n for n in range(1,NM+1) if nmod_mat(n,n,[seq[i+j]%p for i in range(n) for j in range(n)],p).rank()<n]
        r=iv(sing); print('b',b,'a',a,':',r if len(r)<14 else str(r[:14])+'...',flush=True)
