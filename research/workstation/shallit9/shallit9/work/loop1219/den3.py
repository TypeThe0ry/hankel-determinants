import sys; sys.path.insert(0,'.')
from h import *
from math import gcd
from multiprocessing import Pool
a=seq(1<<15)
def v(x,p):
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
        if S==0: out.append((k,None,None)); continue
        g=gcd(H,S); den=abs(S)//g
        out.append((k,den,tuple(v(den,p) for p in (2,3,5,7))))
    return n,len(seen),out
if __name__=='__main__':
    for n,cnt,out in Pool(44).imap(row,range(2,101)):
        S0=[k for k,d,_ in out if d is None]
        ds=[(d,k) for k,d,_ in out if d is not None]
        md=min(ds); n1=sum(1 for d,_ in ds if d==1)
        odd=sum(1 for k,d,e in out if d is not None and e[0]==0)
        no235=sum(1 for k,d,e in out if d is not None and e[0]==0 and e[1]==0 and e[2]==0)
        print(n,'windows',cnt,'S=0:',len(S0),'den=1:',n1,'min den',md,'den odd:',odd,'den coprime to 30:',no235,flush=True)
