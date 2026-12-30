import sys
sys.path.insert(0,'.')
from h import *
from multiprocessing import Pool
a=seq(40000)
def job(args):
    n,k=args
    H,S=HS(a,n,k)
    return (n,k,int(H),int(S))
def vp(x,p):
    if x==0: return 999
    v=0
    while x%p==0: x//=p; v+=1
    return v
if __name__=="__main__":
    lo,hi=int(sys.argv[1]),int(sys.argv[2])
    import pickle
    allR={}
    with Pool(80) as P:
        for n in range(lo,hi):
            seen=set();todo=[]
            for k in range(24*n+64):
                w=tuple(a[k:k+2*n-1])
                if w not in seen: seen.add(w); todo.append((n,k))
            R=P.map(job,todo,chunksize=4)
            allR[n]=[(k,H,S) for _,k,H,S in R]
            line=[n]
            for p in (2,3,5,7):
                row=[]
                for t0 in (0,1,-1,2,-2,-3):
                    # v_p(t_W - t0) = v_p(H+t0 S) - v_p(S)
                    m=max(vp(H+t0*S,p)-vp(S,p) for _,H,S in allR[n] if S!=0)
                    row.append(m)
                line.append((p,row))
            print(*line,flush=True)
    pickle.dump(allR,open('HS_%d_%d.pkl'%(lo,hi),'wb'))
