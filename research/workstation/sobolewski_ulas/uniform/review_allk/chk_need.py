import sys; sys.path.insert(0,'.')
from rc import *
from collections import Counter
def inG(x,l):
    r=x%3**l; return 3**(l-1)+2<=r<=3**l-3**(l-1)-1
def pred_zero(n,k):
    l=1
    while 3**(l-1)<=n+k+3:
        if inG(n,l) and inG(n+k,l): return True
        l+=1
    return False
if __name__=="__main__":
    MM=int(sys.argv[1]); QM=int(sys.argv[2])
    c=Counter(); ex=[]
    for m in range(2,MM+1):
      for q in range(0,QM+1):
        p=pair(m,q)
        if p['Phi']!=0: continue
        pat=tuple(int(p[k]==0) for k in ('d','e','T0','T1','G'))
        if pat!=(0,0,1,1,1): continue
        need=[(3*m-2,3*q+1),(3*m-2,3*q+2),(3*m-1,3*q+1)]
        nd=[(k,n) for k,n in need if not pred_zero(n,k)]
        Pv=[P(m,q,mu,x) for mu,x in ((2,1),(1,2))]
        c[('T0=T1=0, d,e!=0', 'needed' if nd else 'not needed', 'P!=0' if all(Pv) else 'P=0')]+=1
        if len(ex)<8: ex.append((m,q,nd,[str(v) for v in Pv]))
    print(c); print(ex)
    