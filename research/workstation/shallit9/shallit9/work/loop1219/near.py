import sys; sys.path.insert(0,'.')
from h import *
from multiprocessing import Pool
from fractions import Fraction
import pickle
a=seq(1<<16); ab=bytes(a)
def job(n):
    L=2*n-1; seen={}
    for k in range(0,min(len(a)-L, 60*max(L,64))):
        f=ab[k:k+L]
        if f not in seen: seen[f]=k
    out=[]
    for f,k in seen.items():
        H,S=HS(a,n,k); H=int(H);S=int(S)
        out.append((k,Fraction(-H,S) if S else None, H!=0))
    return n,out
if __name__=='__main__':
    ns=list(range(2,201))
    R=dict(Pool(44).map(job,ns[::-1],chunksize=1))
    pickle.dump(R,open('near.pkl','wb'))
    for n in ns:
        o=[(k,t) for k,t,_ in R[n] if t is not None]
        k0,t0=min(o,key=lambda z:abs(z[1])); k2,t2=min(o,key=lambda z:abs(z[1]-2))
        print(n,len(R[n]),'near0: k=%d t=%.3e'%(k0,float(t0)),'| near2: k=%d t-2=%.3e'%(k2,float(t2-2)),'| S=0 count',sum(1 for k,t,_ in R[n] if t is None),flush=True)
