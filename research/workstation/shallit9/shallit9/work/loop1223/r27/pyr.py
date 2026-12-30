import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
from flint import nmod_mat
a=seq(8000); p=3
N=40; KM=1500
Z={}
for n in range(1,N+1):
    for k in range(KM):
        M=nmod_mat(n,n,[a[k+i+j] for i in range(n) for j in range(n)],p)
        Z[(n,k)]=n-M.rank()
# wall coords: row n, column c=k+n-1 ; zero cells are those with corank>0
# check: every maximal horizontal run of zeros in row n (fixed n, consecutive k) is bordered by nonzeros and has length <= window side;
# check pyramid: corank at cell = 1+min distance to non-zero cell in Chebyshev metric (wall coords)
zero={(n,k+n-1) for (n,k),v in Z.items() if v>0}
bad=0;tot=0;maxrun=0
for (n,c) in zero:
    k=c-n+1
    if n<2 or n>N-12 or k<15 or k>KM-15: continue
    d=1
    while all(((n+i,c+j) in zero) for i in range(-d,d+1) for j in range(-d,d+1) if (n+i)>=1): d+=1
    tot+=1
    if Z[(n,k)]!=d: bad+=1
print('cells',tot,'pyramid-mismatch',bad)
