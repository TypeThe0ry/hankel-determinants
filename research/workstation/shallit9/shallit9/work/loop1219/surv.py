import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
import itertools
a=seq(3000); P=2305843009213693951
N=20
wins=[]
for n in range(1,N+1):
    seen=set()
    for k in range(24*n+64):
        w=tuple(a[k:k+2*n-1])
        if w not in seen: seen.add(w); wins.append((n,w))
def test(x):
    for n,w in wins:
        if nmod_mat(n,n,[x[w[i+j]-1]%P for i in range(n) for j in range(n)],P).det()==0:
            return (x,n)
    return (x,0)
if __name__=="__main__":
    R=range(0,7)
    T=[x for x in itertools.product(R,repeat=4) if len(set(x))==4]
    with Pool(90) as p: res=p.map(test,T,chunksize=4)
    sv=[x for x,n in res if n==0]
    from collections import Counter
    print(len(T),len(sv)); print(Counter(n for x,n in res))
    print(sv)
    dead=[(x,n) for x,n in res if n in (4,8,16)]
    out=Counter()
    for x,n0 in dead:
        for n,w in wins:
            if n==n0 and nmod_mat(n,n,[x[w[i+j]-1]%P for i in range(n) for j in range(n)],P).det()==0:
                out[(n,w[:n-1]==w[n:])]+=1
    print(out)
    print([x for x,n in dead if n==16])
