import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
from flint import nmod_mat
a=seq(9000); p=3; N=60; KM=1200
Z={}
for n in range(1,N+1):
    for k in range(KM):
        Z[(n,k)]=nmod_mat(n,n,[a[k+i+j] for i in range(n) for j in range(n)],p).det()==0
bad=0; runs=0
for n in range(2,N-20):
    k=0
    while k<KM-80:
        if Z[(n,k)]:
            k0=k
            while Z[(n,k)]: k+=1
            g=k-k0; runs+=1
            # find column with singular orders run containing n of length>=g-1 bounded by nonsingular, among k' in [k0-n, k0+g]
            ok=False
            for kk in range(max(0,k0-N),k0+g+1):
                if not Z.get((n,kk),False) and not any(Z.get((m,kk),False) for m in [n]): continue
                lo=n
                while lo>=1 and Z[(lo,kk)]: lo-=1
                hi=n
                while hi<=N and Z[(hi,kk)]: hi+=1
                if hi<=N and hi-lo-1>=g-1 and lo<n: ok=True;break
            if not ok: bad+=1; print('fail',n,k0,g)
        else: k+=1
print('runs',runs,'bad',bad)
