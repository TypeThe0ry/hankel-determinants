import sys, math
sys.path.insert(0,'tools')
from seq import prefix
N=int(sys.argv[1]); K=int(sys.argv[2])
a=prefix(K+2*N+4)
prev=[1]*len(a); cur=a[:]
for n in range(1,N):
    nxt=[]
    for k in range(len(cur)-2):
        nxt.append((cur[k]*cur[k+2]-cur[k+1]**2)//prev[k+2])
    prev,cur=cur,nxt
L=2*N-1
def score(k):
    w=a[k:k+L]; best=1.0;bp=0
    for p in range(1,L//2+1):
        mm=sum(1 for t in range(L-p) if w[t]!=w[t+p])/(L-p)
        if mm<best: best,bp=mm,p
    return best,bp
rows=[]
seen={}
for k in range(K+1):
    key=tuple(a[k:k+L])
    if key in seen: continue
    seen[key]=k
    rows.append((math.log10(abs(cur[k])),)+score(k)+(k,))
rows.sort()
print("n=%d distinct windows=%d"%(N,len(rows)))
import statistics as st
xs=[r[0] for r in rows]; ys=[r[1] for r in rows]
mx,my=st.mean(xs),st.mean(ys)
c=sum((x-mx)*(y-my) for x,y in zip(xs,ys))/math.sqrt(sum((x-mx)**2 for x in xs)*sum((y-my)**2 for y in ys))
print("corr(log|H|, mismatch frac)=%.3f"%c)
print("lowest log|H| (log,mismatch,period,k):")
for r in rows[:10]: print("%.2f %.3f p=%d k=%d"%r)
print("most periodic (lowest mismatch):")
for r in sorted(rows,key=lambda r:r[1])[:10]: print("%.2f %.3f p=%d k=%d"%r)
