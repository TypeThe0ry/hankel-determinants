import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
import itertools
a=seq(1<<15); A=bytes(a)
DEAD=set()
for line in open('ch2.log'):
    n=int(line.split()[0]); ks=eval(line.split('char-2 dead (P_W even): ')[1])
    for k in ks: DEAD.add((n,k))
def covered2(n,f):
    for c in range(1,15):
        if nmod_mat(n,n,[(c>>(f[i+j]-1))&1 for i in range(n) for j in range(n)],2).rank()==n: return True
    return False
def find(n):
    L=2*n-1; seen={}
    for k in range(len(A)-L):
        f=A[k:k+L]
        if f not in seen: seen[f]=k
    return [(n,k) for f,k in seen.items() if (n,k) not in DEAD and not covered2(n,f)]
def field(K):
    POL={2:0b111,3:0b1011}[K]
    def mulx(u):
        u<<=1; return u^POL if u>>K else u
    M=[]
    for e in range(1<<K):
        cols=[];b=e
        for i in range(K): cols.append(b); b=mulx(b)
        M.append([[(cols[j]>>i)&1 for j in range(K)] for i in range(K)])
    return M
F={2:field(2),3:field(3)}
def test(arg):
    (n,k),K=arg; M=F[K]; f=A[k:k+2*n-1]; hits=0
    for t in itertools.product(range(1<<K),repeat=4):
        if t[0]!=0 or len(set(t))==1: continue
        if all(x<2 for x in t): continue   # pure F2 codings already known to fail
        rows=[[M[t[f[i+j]-1]][r][c] for j in range(n) for c in range(K)] for i in range(n) for r in range(K)]
        if nmod_mat(n*K,n*K,[x for rw in rows for x in rw],2).rank()==n*K: hits+=1
    return (n,k),K,hits
if __name__=='__main__':
    P=Pool(44)
    sp=[c for L in P.map(find,range(1,201)) for c in L]
    print('sporadic cells n<=200:',len(sp),sp,flush=True)
    for K in (2,3):
        res=P.map(test,[(c,K) for c in sp])
        bad=[c for c,_,h in res if h==0]
        print('F_%d codings (t1=0, not all in F2):'%(1<<K),'cells with no covering coding:',bad,'min #covering codings',min(h for _,_,h in res),flush=True)
