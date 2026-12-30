import sys, random; sys.path.insert(0,'tools')
from seq import prefix
p=2305843009213693951
N=int(sys.argv[1])
a=[x for x in prefix(2*N+10)]
# H[n][k] mod p for k=0,1 via DJ (rows over k in 0..2N)
W=len(a)
rows=[[1]*W,[x%p for x in a]]
for n in range(1,N+1):
    prev,cur=rows[-2],rows[-1]
    nx=[]
    for k in range(len(cur)-2):
        d=prev[k+2]; assert d
        nx.append((cur[k]*cur[k+2]-cur[k+1]**2)*pow(d,p-2,p)%p)
    rows.append(nx)
H0=[r[0] for r in rows]; H1=[r[1] for r in rows]
beta=[None]+[H0[n+1]*H0[n-1]%p*pow(H0[n]*H0[n]%p,p-2,p)%p for n in range(1,N)]
alpha=[H1[n+1]*pow(H0[n+1],p-2,p)-H1[n]*pow(H0[n],p-2,p) for n in range(0,N)]
alpha=[x%p for x in alpha]
def rank(M):
    M=[r[:] for r in M]; rk=0
    for c in range(len(M[0])):
        pv=next((r for r in range(rk,len(M)) if M[r][c]),None)
        if pv is None: continue
        M[rk],M[pv]=M[pv],M[rk]; iv=pow(M[rk][c],p-2,p); M[rk]=[x*iv%p for x in M[rk]]
        for r in range(len(M)):
            if r!=rk and M[r][c]:
                f=M[r][c]; M[r]=[(x-f*y)%p for x,y in zip(M[r],M[rk])]
        rk+=1
    return rk
def ker_rank(x,R):
    L=len(x)
    M=max(8,(L-2)//(2**R)-1)
    vecs=[[x[(2**r)*n+b] for n in range(M)] for r in range(R+1) for b in range(2**r) if (2**r)*(M-1)+b<L]
    return len(vecs),rank(vecs),M
rnd=[random.randrange(p) for _ in range(N)]
for name,x in (("beta",beta[1:]),("alpha",alpha),("random",rnd),("a(t)",[v%p for v in a[:N]])):
    print(name,[ker_rank(x,R) for R in (2,3,4)],flush=True)
