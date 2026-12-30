import sys, random, itertools, time
sys.path.insert(0,'/tmp/s9/shallit9/tools')
from seq import prefix
from flint import nmod_mat
P=(1<<61)-1
def wall(a,nmax):
    W=len(a); H=[[1]*W,[x%P for x in a]]
    for n in range(1,nmax):
        pr,cu=H[n-1],H[n]; nx=[]
        for k in range(W-2*(n+1)):
            den=pr[k+2]
            num=(cu[k]*cu[k+2]-cu[k+1]**2)%P
            nx.append(num*pow(den,P-2,P)%P)
        H.append(nx)
    return H
NMAX=int(sys.argv[1]); KMAX=int(sys.argv[2]); DEG=int(sys.argv[3]); CDEG=int(sys.argv[4]); NROWS=int(sys.argv[5])
STR=[int(x) for x in sys.argv[6].split(',')]; SH=int(sys.argv[7])
rnd=random.Random(1)
ours=prefix(KMAX+2*NMAX+10)
ctrl=[rnd.randint(1,10**6) for _ in ours]
vars_=[(s,c,d) for s in STR for c in range(SH) for d in range(SH)]
cb=[(i,j) for i in range(CDEG+1) for j in range(CDEG+1-i)]
mons=[()]
for dgr in range(1,DEG+1): mons+=list(itertools.combinations_with_replacement(range(len(vars_)),dgr))
ncol=len(mons)*len(cb)
nmax_row=(NMAX-SH)//max(STR); kmax_row=(KMAX-SH)//max(STR)
def run(name,a):
    t=time.time(); H=wall(a,NMAX)
    rr=random.Random(7)
    pts=[(n,k) for n in range(5,nmax_row) for k in range(0,kmax_row)]
    rr.shuffle(pts); pts=pts[:NROWS]
    M=[]
    for (n,k) in pts:
        vals=[H[s*n+c][s*k+d] for (s,c,d) in vars_]
        mv=[]
        for m in mons:
            v=1
            for i in m: v=v*vals[i]%P
            mv.append(v)
        for (i,j) in cb:
            f=pow(n,i,P)*pow(k,j,P)%P
            M+=[v*f%P for v in mv]
    A=nmod_mat(len(pts),ncol,M,P)
    r=A.rank()
    print(name,'vars',len(vars_),'cols',ncol,'rows',len(pts),'rank',r,'nullity',ncol-r,round(time.time()-t,1),flush=True)
for name,a in (('ours',ours),('rand',ctrl)): run(name,a)
