import sys; sys.path.insert(0,'.')
from h import *
from multiprocessing import Pool
import collections
a=seq(1<<15)
def v(x,p):
    if x==0: return 99
    c=0
    while x%p==0: x//=p; c+=1
    return c
def row(n):
    L=2*n-1; seen={}
    for k in range(len(a)-L):
        f=tuple(a[k:k+L])
        if f not in seen: seen[f]=k
    out=[]
    for f,k in seen.items():
        H,S=[int(y) for y in HS(a,n,k)]
        if S: out.append((v(H,2)-v(S,2),v(H,3)-v(S,3),k))
    return n,out
if __name__=='__main__':
    tot=collections.Counter(); 
    for n,out in Pool(44).imap(row,range(16,121)):
        m2=max(out); m3=max((b,k) for _,b,k in out)
        for d,_,_ in out: tot[d]+=1
        if n%4==0 or m2[0]>=9: print(n,'max v2(H)-v2(S) =',m2[0],'at k',m2[2],' max v3 diff',m3,flush=True)
    N=sum(tot.values()); print('distribution of d=v2(H)-v2(S):',[(d,round(c/N,5)) for d,c in sorted(tot.items())])
