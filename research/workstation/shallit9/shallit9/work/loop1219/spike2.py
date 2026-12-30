import sys; sys.path.insert(0,'.')
from h import *
from fractions import Fraction as F
from multiprocessing import Pool
import collections, pickle
a=seq(1<<15)
def row(n):
    L=2*n-1; seen={}
    for k in range(len(a)-L):
        f=tuple(a[k:k+L])
        if f not in seen: seen[f]=k
    out=[]
    for f,k in seen.items():
        H,S=[int(y) for y in HS(a,n,k)]
        out.append((n,k,float(F(-H,S)+F(9,4))))
    return out
if __name__=='__main__':
    R=[c for r in Pool(44).imap(row,range(60,131)) for c in r]
    pickle.dump(R,open('spike.pkl','wb'))
    def coord(n,k):
        L=2*n-1; m=(L-2).bit_length()          # 2^m >= L-1
        P=1<<m; q=k>>m
        return (a[q],a[q+1]), (k%P)/P, (k+n-1)%P/P, m
    sp=[c for c in R if abs(c[2])>0.5]
    B=16
    def hist(C,idx):
        h=[0]*B
        for n,k,_ in C: h[int(coord(n,k)[idx]*B)]+=1
        return h
    for idx,name in ((1,'start offset / 2^m'),(2,'centre offset / 2^m')):
        hs=hist(sp,idx); ha=hist(R,idx)
        print(name); print('  spikes  :',hs); print('  expected:',[round(v*len(sp)/len(R),1) for v in ha])
    cp=collections.Counter(coord(n,k)[0] for n,k,_ in sp); ca=collections.Counter(coord(n,k)[0] for n,k,_ in R)
    print('ancestor pair: spikes vs expected:',[(p,cp.get(p,0),round(ca[p]*len(sp)/len(R),1)) for p in sorted(ca)])
    # finer: centre offset in 64 bins, chi-square
    B=64; hs=hist(sp,2); ha=hist(R,2)
    chi=sum((hs[i]-ha[i]*len(sp)/len(R))**2/(ha[i]*len(sp)/len(R)) for i in range(B) if ha[i])
    print('chi2 (64 bins, centre): %.1f  (dof ~63)'%chi, 'top bins:',sorted([(hs[i],round(ha[i]*len(sp)/len(R),1),i) for i in range(B)],reverse=True)[:6])
    # by 2-adic position of centre in absolute terms: v2 of (k+n-1) and of k
    def v2(x): return (x&-x).bit_length()-1 if x else 20
    print('v2(k+n-1)>=3 fraction: spikes %.3f all %.3f'%(sum(v2(k+n-1)>=3 for n,k,_ in sp)/len(sp),sum(v2(k+n-1)>=3 for n,k,_ in R)/len(R)))
