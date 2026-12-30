from vec import *
EMAX=5; WN,WM=4,12
RM=(1<<EMAX)*(WN+1)+2; KM=(1<<EMAX)*(WM+2)+2
def rowjob(r):
    out=[]
    mask=(1<<(r+1))-1
    for k in range(KM):
        T=-(-(r+1)//3)
        v=rank_rows([(E[b]>>(k+i))&mask for i in range(T) for b in (2,3,4)],r+1)==r+1
        s=rank_rows([(X>>(k+i))&mask for i in range(r+1)],r+1)==r+1
        out.append((v,s))
    return out
if __name__=='__main__':
    W=Pool(44).map(rowjob,range(RM),chunksize=1)
    for idx,name in [(0,'vector(e2,e3,e4) perfect-cell'),(1,'scalar x mod 2')]:
        seen=set(); cum=[]
        for e in range(EMAX+1):
            q=1<<e
            for rho in range(q):
                for ka in range(q):
                    seen.add(tuple(W[q*n+rho][q*m+ka][idx] for n in range(1,WN+1) for m in range(1,WM+1)))
            cum.append(len(seen))
        print(name,'cumulative kernel samples',cum,'max possible',[sum(4**i for i in range(e+1)) for e in range(EMAX+1)])
        print('  density of nonzero cells', sum(W[r][k][idx] for r in range(8,RM) for k in range(KM))/((RM-8)*KM))
