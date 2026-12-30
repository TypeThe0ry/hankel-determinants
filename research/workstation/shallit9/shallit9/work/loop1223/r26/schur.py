import sys, random
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
from flint import fmpz_mat, fmpz
from math import gcd
a=seq(20000)
def M(n,k,rows,cols): return fmpz_mat([[a[k+i+j] for j in cols] for i in rows])
random.seed(1)
for n in (16,24,32,48,64):
    ev=list(range(0,n,2)); od=list(range(1,n,2))
    hits=0; tot=0; ratio=[]
    for k in random.sample(range(5000),60):
        H=int(M(n,k,range(n),range(n)).det())
        E=int(M(n,k,ev,ev).det())
        g=gcd(H,E) if E else 0
        tot+=1
        if E and H%E==0: hits+=1
        ratio.append(len(str(abs(g))) if g else -1)
    print(n,'E|H in',hits,'of',tot,' digits of gcd(H,E):',sorted(ratio)[::6],flush=True)
