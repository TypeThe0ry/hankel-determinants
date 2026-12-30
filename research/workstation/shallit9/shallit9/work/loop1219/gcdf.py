import sys; sys.path.insert(0,'.')
from h import *
from math import gcd
from multiprocessing import Pool
from flint import fmpz, fmpz_mat
a=seq(1<<15)
d2=[a[i+2]-2*a[i+1]+a[i] for i in range(len(a)-2)]
def row(n):
    L=2*n-1; seen={}
    for k in range(len(a)-L):
        f=tuple(a[k:k+L])
        if f not in seen: seen[f]=k
    res=[]; okS=True
    for f,k in seen.items():
        H,S=[int(y) for y in HS(a,n,k)]
        if n<=30:
            D=int(fmpz_mat(n-1,n-1,[d2[k+i+j] for i in range(n-1) for j in range(n-1)]).det())
            okS&=(abs(D)==abs(S))
        g=gcd(H,S)
        if g==0: continue
        # strip small primes
        sm={}
        for q in (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47):
            while g%q==0: g//=q; sm[q]=sm.get(q,0)+1
        res.append((k,sm,g))
    return n,okS,res
if __name__=='__main__':
    import collections
    for n,okS,res in Pool(44).imap(row,list(range(16,101,4))):
        big=[(g,k) for k,sm,g in res if g>1]
        mx=max(big) if big else (1,0)
        e2=max(sm.get(2,0) for _,sm,_ in res); e3=max(sm.get(3,0) for _,sm,_ in res)
        print(n,'S=±H_{n-1}(Δ²a):',okS if n<=30 else '-','windows',len(res),'with cofactor>1 (primes>47):',len(big),'max cofactor',mx,'max v2,v3 of gcd',e2,e3,flush=True)
