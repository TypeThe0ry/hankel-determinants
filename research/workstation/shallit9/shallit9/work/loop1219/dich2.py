import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
import itertools
from collections import Counter
a=seq(1<<15); P=2305843009213693951
cods=[(0,0,1,0),(0,1,0,0),(0,0,1,1),(1,1,0,0),(0,1,0,1)]
def job(args):
    n,k=args; w=a[k:k+2*n-1]; out=[]
    for c in cods:
        v=[c[x-1] for x in w]
        if nmod_mat(n,n,[v[i+j] for i in range(n) for j in range(n)],P).det()==0:
            rows={}
            eq=False
            for i in range(n):
                t=tuple(v[i:i+n])
                if t in rows: eq=True;break
                rows[t]=i
            zr = any(not any(v[i:i+n]) for i in range(n))
            out.append((c,eq,zr))
    return n,k,out
if __name__=="__main__":
    lo,hi=int(sys.argv[1]),int(sys.argv[2])
    C=Counter(); spor=[]
    with Pool(90) as pool:
        for n in range(lo,hi):
            seen=set();todo=[]
            for k in range(24*n+64):
                w=tuple(a[k:k+2*n-1])
                if w not in seen: seen.add(w); todo.append((n,k))
            for n_,k,out in pool.map(job,todo,chunksize=2):
                for c,eq,zr in out:
                    C[(c,'eqrows' if eq else 'zerorow' if zr else 'SPORADIC')]+=1
                    if not eq and not zr: spor.append((n_,k,c))
    for key in sorted(C): print(key,C[key])
    print('sporadic count',len(spor)); print(sorted(spor,key=lambda t:(t[2],t[0]))[:200])
    print(Counter(n for n,k,c in spor))
