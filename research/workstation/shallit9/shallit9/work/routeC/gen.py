# compute H_n(w) exactly over all distinct windows; store pickles
import sys, pickle, os
from multiprocessing import Pool
from flint import fmpz_mat
def seq(L):
    s=[1]; rule={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}
    while len(s)<L:
        t=[]
        for c in s: t+=rule[c]
        s=t
    return s[:L]
U=seq(1<<17)
def firstpos(n):
    m=2*n-1; seen={}
    for k in range(len(U)-m):
        key=bytes(U[k:k+m])
        if key not in seen: seen[key]=k
    return sorted(seen.values())
def H(args):
    n,k=args
    M=fmpz_mat(n,n,[U[k+i+j] for i in range(n) for j in range(n)])
    return int(M.det())
def do(n):
    ps=firstpos(n)
    if len(ps)!=14*n-14: print("count",n,len(ps),flush=True)
    return n,[(k,H((n,k))) for k in ps]
if __name__=="__main__":
    N=int(sys.argv[1]); out={}
    with Pool(32) as p:
        for n,r in p.imap_unordered(do,range(2,N+1)):
            out[n]=r
            print(n,len(r),flush=True)
    pickle.dump(out,open("H.pkl","wb"))
