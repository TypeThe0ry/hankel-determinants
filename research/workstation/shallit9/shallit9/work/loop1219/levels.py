import numpy as np, collections
from scipy import ndimage
V=np.load('v2wall.npy').astype(np.int32)
NM,K=V.shape[0]-1,V.shape[1]
M=K-NM
# T[n][m], m=k+n-1 ; use n in 1..NM, m in NM..M+... keep cells with k=m-n+1 in [0,K)
T=-np.ones((NM+1,M),dtype=np.int32)
for n in range(1,NM+1):
    ms=np.arange(NM,M); T[n,NM:M]=V[n,ms-n+1]
R=T[1:,NM:M].copy()   # rows n=1..NM
valid=np.ones_like(R,dtype=bool)
level=0; stats=[]
while True:
    mask=R>0
    if not mask.any(): break
    level+=1
    lab,num=ndimage.label(mask)
    sl=ndimage.find_objects(lab)
    nsq=0;ninc=0;sides=collections.Counter(); bad=0; viol=0
    D=np.zeros_like(R)
    for idx,s in enumerate(sl):
        h=s[0].stop-s[0].start; w=s[1].stop-s[1].start
        # skip components touching the array border (incomplete)
        if s[0].start==0 or s[0].stop==R.shape[0] or s[1].start==0 or s[1].stop==R.shape[1]:
            ninc+=1; R[s][lab[s]==idx+1]=0; continue
        full=(lab[s]==idx+1).all()
        if h==w and full:
            nsq+=1; sides[h]+=1
            i=np.arange(h)[:,None]; j=np.arange(h)[None,:]
            d=np.minimum(np.minimum(i+1,h-i),np.minimum(j+1,h-j))
            if (R[s]<d).any(): viol+=1
            R[s]=np.maximum(R[s]-d,0)
        else:
            bad+=1; R[s][lab[s]==idx+1]=0
    stats.append((level,num,nsq,bad,ninc,viol,sorted(sides.items())[:12]))
    print('level',level,'components',num,'full squares',nsq,'non-square',bad,'touching border(skipped)',ninc,'depth-bound violations',viol,'sides',sorted(sides.items())[:14],flush=True)
    if level>12: break
