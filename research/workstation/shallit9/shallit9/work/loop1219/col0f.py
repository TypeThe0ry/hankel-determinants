import sys; sys.path.insert(0,'.')
from h import *
import numpy as np, pickle
from multiprocessing import Pool
a=np.array(seq(1<<13),dtype=np.float64)
R=pickle.load(open('col0.pkl','rb'))
def f(n):
    idx=np.add.outer(np.arange(n),np.arange(n)); M=a[idx]
    y=np.linalg.solve(M,np.ones(n)); K=y.sum()
    return n,-1/K,np.linalg.cond(M)
if __name__=='__main__':
    ns=list(range(6,3001))
    out=Pool(40).map(f,ns,chunksize=20)
    # validate float vs exact for n<=400
    err=max(abs(t-(-R[n][0]/R[n][1])) for n,t,c in out if n<=400)
    print('max float-vs-exact error n<=400: %.2e'%err,' max cond %.2e'%max(c for _,_,c in out))
    x=np.array([t for _,t,_ in out])+2.25
    for lo,hi in ((6,25),(25,100),(100,400),(400,1000),(1000,2000),(2000,3001)):
        seg=[(abs(x[i]),ns[i]) for i in range(len(ns)) if lo<=ns[i]<hi]
        print(lo,hi,'max |t_W+9/4| = %.4f at n=%d ; median %.4f'%(max(seg)[0],max(seg)[1],sorted(seg)[len(seg)//2][0]))
    top=sorted([(abs(x[i]),ns[i]) for i in range(len(ns)) if ns[i]>=25],reverse=True)[:15]
    print('largest deviations n>=25:',[(n,round(v,3)) for v,n in top])
    np.save('col0x.npy',x)
