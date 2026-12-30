import sys; sys.path.insert(0,'.')
from h import seq
import collections
def bm2(bits):
    # returns profile jump list (n, L) over GF(2) using int bitmasks
    C=1;B=1;L=0;m=1;S=0;out=[]
    # S holds reversed prefix: bit i = s[n-i] after shift
    for n,b in enumerate(bits):
        S=(S<<1)|b
        d=bin(C & S).count('1')&1
        if d==0: m+=1
        elif 2*L<=n:
            T=C; C^=B<<m; L=n+1-L; B=T; m=1; out.append(L)
        else:
            C^=B<<m; m+=1
    return out
N=1<<16
a=seq(N+10)
for k in [0,1,2,3,5,8]:
    for name,cod in [('mod2',{1:1,2:0,3:1,4:0})]:
        o=bm2([cod[x] for x in a[k:k+N]])
        gaps=[o[0]]+[o[i]-o[i-1] for i in range(1,len(o))]
        c=collections.Counter(gaps)
        # record gaps
        rec=[];mx=0
        for L,g in zip(o,gaps):
            if g>mx: mx=g; rec.append((L-g,g))
        print(k,name,'#normal',len(o),'maxgap',max(gaps),sorted(c.items()),'records(r,gap)',rec)
