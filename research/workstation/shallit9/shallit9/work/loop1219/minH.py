import sys; sys.path.insert(0,'.')
from h import *
from multiprocessing import Pool
import math
a=seq(1<<13)
def f(n):
    best=None; s=0; K=3000
    for k in range(K):
        x=abs(int(hank(a,n,k).det()))
        l=math.log(x) if x else -1e9
        s+=l
        if best is None or l<best[0]: best=(l,k,x if x<10**12 else None)
    return n,best,s/K
if __name__=='__main__':
    for n,b,m in Pool(40).map(f,list(range(4,161,4))+[11,15,31,63,127]):
        print(n,'min log|H| %.1f at k=%d'%(b[0],b[1]),'value',b[2],' mean log|H| %.1f  (n log n /2 = %.1f)'%(m,n*math.log(n)/2))
