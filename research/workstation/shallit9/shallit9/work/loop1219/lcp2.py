import sys; sys.path.insert(0,'.')
from h import seq
from multiprocessing import Pool
NN=1300; a=seq(1<<14); PR=[2]; RMAX=400
def prof(s,p):
    C=[1];B=[1];L=0;m=1;b=1;out=[]
    for n in range(len(s)):
        d=s[n]
        for i in range(1,L+1):
            if i<len(C): d+=C[i]*s[n-i]
        d%=p
        if d==0: m+=1
        else:
            coef=d*pow(b,p-2,p)%p
            if 2*L<=n:
                Tm=C[:]
                if len(C)<len(B)+m: C+= [0]*(len(B)+m-len(C))
                for i,x in enumerate(B): C[i+m]=(C[i+m]-coef*x)%p
                L=n+1-L;B=Tm;b=d;m=1
            else:
                if len(C)<len(B)+m: C+= [0]*(len(B)+m-len(C))
                for i,x in enumerate(B): C[i+m]=(C[i+m]-coef*x)%p
                m+=1
        out.append(L)
    return out
def job(k):
    res=[]
    for p in PR:
        L=prof([x%p for x in a[k:k+NN]],p)   # L[N-1]=L_N
        Ts=[]
        for r in range(1,RMAX+1):
            T=r+1
            while T+r<=NN and not (r+1<=L[T+r-1]<=T): T+=1
            Ts.append(T if T+r<=NN else 10**6)
        res.append(Ts)
    return res
if __name__=='__main__':
    ks=list(range(0,8000))
    R=Pool(44).map(job,ks,chunksize=4)
    W=[max(R[i][0][r-1] for i in range(len(ks)))-(r+1) for r in range(1,RMAX+1)]
    print(W)
    import collections
    print(max(W), [ (r+1,w) for r,w in enumerate(W) if w>=max(W)-4])
