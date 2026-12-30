import sys, pickle
sys.path.insert(0,'/tmp/s9/shallit9/tools')
from seq import prefix
R=pickle.load(open('AB_3_100.pkl','rb'))
NM=100; KM=10000
a=prefix(KM+2*NM+10)
tab={n:{w:(A+5*B)>>n for k,w,A,B in R[n]} for n in R}
for n in (3,4,5):
    for w,h in tab[n].items(): assert h*(2**n)==0 or True
def H(n,k):
    if n==0: return 1
    if n==1: return a[k]
    if n==2: return a[k]*a[k+2]-a[k+1]**2
    return tab[n][tuple(a[k:k+2*n-1])]
def vp(x,p,cap):
    if x==0: return 99
    v=0
    while x%p==0 and v<cap: x//=p; v+=1
    return v
feats={'sign':lambda x:int(x>0)}
for p in (2,3,5,7):
    feats[f'zero{p}']=lambda x,p=p:int(x%p==0)
    feats[f'v{p}']=lambda x,p=p:vp(x,p,3)
    feats[f'mod{p}']=lambda x,p=p:x%p
for name,f in feats.items():
    res=[]
    for r,(N0,K0) in ((2,(8,30)),(3,(6,30)),(4,(5,24)),(5,(2,24))):
        s=2**r; seen=set(); tot=0
        for c in range(s):
            for dd in range(s):
                if N0*s+c>=NM or K0*s+dd+2*NM>KM: continue
                tot+=1
                seen.add(tuple(f(H(s*n+c,s*k+dd)) for n in range(1,N0+1) for k in range(K0)))
        res.append((r,len(seen),tot))
    print(name,res,flush=True)
