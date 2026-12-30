import sys, math
sys.path.insert(0,'tools')
from seq import prefix
N=int(sys.argv[1]); K=int(sys.argv[2])
a=prefix(K+2*N+4)
prev=[1]*len(a); cur=a[:]
out=[]
for n in range(1,N):
    nxt=[]
    for k in range(len(cur)-2):
        d=prev[k+2]; num=cur[k]*cur[k+2]-cur[k+1]**2
        assert d!=0
        q,r=divmod(num,d); assert r==0
        nxt.append(q)
    prev,cur=cur,nxt
    m=n+1
    vals=cur[:K+1]
    lg=[math.log10(abs(v)) for v in vals]
    j=min(range(len(lg)),key=lambda i:lg[i])
    J=max(range(len(lg)),key=lambda i:lg[i])
    out.append((m,j,lg[j],lg[J],sum(lg)/len(lg), min(abs(v) for v in vals)))
    print(m,"minlog10 %.2f at k=%d  max %.2f  mean %.2f  min|H|=%d"%(lg[j],j,lg[J],out[-1][4],out[-1][5]),flush=True)
