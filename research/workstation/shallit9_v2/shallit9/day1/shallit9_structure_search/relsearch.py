import sys, random, itertools, time
sys.path.insert(0,'/tmp/s9/shallit9/tools')
from seq import prefix
from flint import nmod_mat
P=(1<<61)-1
def wall(a,nmax,kmax):
    W=len(a); H=[[1]*W,[x%P for x in a]]
    for n in range(1,nmax):
        pr,cu=H[n-1],H[n]; nx=[]
        for k in range(W-2*(n+1)):
            den=pr[k+2]
            num=(cu[k]*cu[k+2]-cu[k+1]**2)%P
            if den==0: raise Exception('zero div')
            nx.append(num*pow(den,P-2,P)%P)
        H.append(nx)
    return H
NMAX=int(sys.argv[1]); KMAX=int(sys.argv[2]); DEG=int(sys.argv[3])
rnd=random.Random(1)
ours=prefix(KMAX+2*NMAX+10)
ctrl=[rnd.randint(1,10**6) for _ in ours]
# second control: same morphism-type random 2-uniform automatic sequence
def automatic(mor,L):
    w=[1]
    while len(w)<L: w=[c for x in w for c in mor[x]]
    return w[:L]
W=[0]+[rnd.randint(1,10**9) for _ in range(4)]
ctrl2=[W[x] for x in ours]
vars_=[(0,c,d) for c in range(3) for d in range(3)]+[(1,c,d) for c in range(3) for d in range(3)]
def run(name,a,nrange,krange,nrows):
    t=time.time(); H=wall(a,NMAX,KMAX)
    rows=[]
    rr=random.Random(7)
    pts=[(n,k) for n in range(*nrange) for k in range(*krange)]
    rr.shuffle(pts)
    mons=[()]
    for dgr in range(1,DEG+1):
        mons+=list(itertools.combinations_with_replacement(range(len(vars_)),dgr))
    ncol=len(mons)
    pts=pts[:nrows]
    M=[]
    for (n,k) in pts:
        vals=[]
        for (t_,c,d) in vars_:
            vals.append(H[n+c][k+d] if t_==0 else H[2*n+c][2*k+d])
        row=[]
        for m in mons:
            v=1
            for i in m: v=v*vals[i]%P
            row.append(v)
        M+=row
    A=nmod_mat(len(pts),ncol,M,P)
    r=A.rank()
    print(name,'cols',ncol,'rows',len(pts),'rank',r,'nullity',ncol-r,round(time.time()-t,1),flush=True)
nrows=int(sys.argv[4])
for name,a in (('ours',ours),('rand',ctrl),('auto2',ctrl2)):
    run(name,a,(6,NMAX//2-3),(0,KMAX//2-6),nrows)
