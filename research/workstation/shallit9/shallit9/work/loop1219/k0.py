import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
a=seq(2000)
primes=[p for p in range(2,200) if all(p%q for q in range(2,int(p**.5)+1))]
def job(n):
    out={}
    for k in (0,1,2,3):
        L=[a[k+i+j] for i in range(n) for j in range(n)]
        out[k]=[p for p in primes if nmod_mat(n,n,[x%p for x in L],p).det()==0]
    return n,out
if __name__=="__main__":
    with Pool(80) as P: R=P.map(job,range(1,401))
    for k in (0,1,2,3):
        first={}
        for n,out in R:
            for p in out[k]:
                first.setdefault(p,n)
        surv=[p for p in primes if p not in first]
        print('k=',k,'primes with no zero for n<=400:',surv,' latest first-zero:',sorted(first.items(),key=lambda x:-x[1])[:6])
