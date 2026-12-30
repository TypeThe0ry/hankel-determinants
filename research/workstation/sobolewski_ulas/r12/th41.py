import numpy as np, sys
N=int(sys.argv[1]); Q=N//4+3
phi=lambda x:(x*x+1)/(x*x+4*x-2)
X=np.zeros(Q+1); X[1]=1; X[2]=-1/3; X[3]=phi(1.0)
for q in range(4,Q+1):
    m,r=divmod(q,4)
    X[q]= X[m]/4 if r==0 else phi(X[m]) if r==1 else -1/3 if r==2 else phi(X[m+1])
F=lambda x:-(2*x+1)/((x-2)*(x*x+2*x+2)); G=lambda x:x/(2*x+1)
th=np.zeros(N+1); th[2]=.5; th[3]=1/3
for n in range(4,N+1):
    q,r=divmod(n,4); n0=-(-n//4)
    inc=F(X[q]) if r<2 else G(X[q]) if r==2 else G(X[q+1])
    th[n]=th[n0]+inc
np.save('th41.npy',th); np.save('x41.npy',X)
def b4(m):
    s=''
    while m: s=str(m%4)+s; m//=4
    return s
idx=np.argsort(np.abs(th[2:]))[:40]+2
for n in idx: print(n,b4(n-1),b4(n),'%.3e'%th[n])
print('min',th[2:].min(),'max',th[2:].max(), 'neg count',(th[2:]<0).sum())
