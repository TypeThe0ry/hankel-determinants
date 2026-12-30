import sys; sys.path.insert(0,'.')
from h import *
from multiprocessing import Pool
import pickle
a=seq(1<<12)
def v2(x):
    x=abs(int(x)); c=0
    if x==0: return -1
    while x%2==0: x//=2; c+=1
    return c
def cell(args):
    n,k=args; return (n,k,v2(hank(a,n,k).det()))
def smith_exp(j):
    p=2**j; u=a[p:2*p]
    Sn=fmpz_mat(p,p,[u[(i+k)%p] for i in range(p) for k in range(p)]).snf()
    return sorted([v2(Sn[i,i]) for i in range(p)],reverse=True)
if __name__=='__main__':
    out={}
    for j in (5,6,7,8):
        p=2**j; v=(p+{1:-2,2:10,0:6}[j%3])//14; R=v+2
        E=smith_exp(j); h=sum(E)
        cells=[(n,m-n+1) for n in range(p-R,p+2+R) for m in range(2*p-1-R,2*p+1+R)]
        res=Pool(44).map(cell,cells,chunksize=4)
        V={(n,k+n-1):val for n,k,val in res}
        out[j]=V
        eps=a[p-1]-a[2*p-1]
        # per ring stats
        print('j',j,'p',p,'v_j',v,'eps',eps,'Smith exps desc',[e for e in E if e>0],'h',h)
        for r in range(0,R+1):
            ring=[(n,m) for (n,m) in V if max(max(p-n,n-p-1,0),max(2*p-1-m,m-2*p,0))==r]
            pred=h-sum(E[:r])
            vals={}
            for n,m in ring:
                k=m-n+1; c=max(0,p-k)   # left overhang letters
                d=V[(n,m)]-pred
                vals.setdefault(d,[]).append((n-p,k-p))
            summ={d:len(x) for d,x in vals.items()}
            print('  ring',r,'pred',pred,'#cells',len(ring),'deviation histogram (v2-pred: count)',dict(sorted(summ.items())), 'right-half only:',dict(sorted({d:sum(1 for (dn,dk) in x if dk>=0) for d,x in vals.items()}.items())))
    pickle.dump(out,open('ring.pkl','wb'))
