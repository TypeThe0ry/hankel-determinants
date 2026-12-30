import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
import itertools
from collections import Counter
a=seq(6000); P=2305843009213693951
N=int(sys.argv[1]); TOP=int(sys.argv[2])
wins=[]
for n in range(1,N+1):
    seen=set()
    for k in range(24*n+64):
        w=tuple(a[k:k+2*n-1])
        if w not in seen: seen.add(w); wins.append((n,w,w[:n-1]==w[n:]))
def test(x):
    for n,w,per in wins:
        if nmod_mat(n,n,[x[w[i+j]-1] for i in range(n) for j in range(n)],P).det()==0:
            return (x,n,per)
    return (x,0,False)
if __name__=="__main__":
    T=[x for x in itertools.product(range(1,TOP+1),repeat=4) if len(set(x))==4]
    with Pool(90) as p: res=p.map(test,T,chunksize=4)
    print(len(T),Counter((n,per) for x,n,per in res))
    print([(x,n) for x,n,per in res if n>=9 and not per])
