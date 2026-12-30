import sys; sys.path.insert(0,'.')
from h import seq
from multiprocessing import Pool
import collections
N=1<<19
a=seq(N); x=bytes(c&1 for c in a)
def bm2(bits):
    C=1;B=1;L=0;m=1;S=0;out=[]
    for n,b in enumerate(bits):
        S=(S<<1)|b
        d=bin(C & S).count('1')&1
        if d==0: m+=1
        elif 2*L<=n:
            T=C; C^=B<<m; out.append((L,n+1-L)); L=n+1-L; B=T; m=1
        else:
            C^=B<<m; m+=1
    return out
def job(f): return bm2(f)
if __name__=='__main__':
    for LL,q in [(2048,2048),(4096,4096),(8192,8192)]:
        seen={}
        for k in range(0,25*q):
            f=x[k:k+LL]
            if f not in seen: seen[f]=k
        fs=list(seen)
        R=Pool(44).map(job,fs,chunksize=16)
        best={}
        for f,o in zip(fs,R):
            for l,l2 in o:
                if l<8: continue
                oc=l.bit_length()
                rat=l2/(l+1)
                if oc not in best or rat>best[oc][0]: best[oc]=(round(rat,4),l,l2,seen[f])
        print('L',LL,'factors',len(fs))
        for oc in sorted(best): print('  l in [%d,%d):'%(1<<(oc-1),1<<oc),best[oc],flush=True)
