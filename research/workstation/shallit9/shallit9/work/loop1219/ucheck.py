import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
from multiprocessing import Pool
a=seq(1<<16); P=2305843009213693951
u=[1 if x in (2,3) else 0 for x in a]
def job(args):
    n,k=args
    L=[u[k+i+j] for i in range(n) for j in range(n)]
    return (n,k,nmod_mat(n,n,L,P).det()==0, nmod_mat(n,n,L,2).det()==0, nmod_mat(n,n,L,3).det()==0)
if __name__=="__main__":
    ns=list(range(1,201))+[256,300,384,512,640]
    with Pool(90) as pool:
        for n in ns:
            seen=set();todo=[]
            for k in range(24*n+64):
                w=tuple(u[k:k+2*n-1])
                if w not in seen: seen.add(w); todo.append((n,k))
            R=pool.map(job,todo,chunksize=2)
            z=[k for _,k,z0,_,_ in R if z0]
            if z or n%20==0 or n>200:
                print(n,'factors',len(todo),'zeros over Z(mod P):',len(z),z[:5],' zeros mod2:',sum(r[3] for r in R),' mod3:',sum(r[4] for r in R),flush=True)
