import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
from flint import fmpz_mat, fmpq_mat, fmpq
a=seq(8000)
def weights(n,k):
    # kernel vector u of the (n-1) x n difference Hankel block, C_j proportional to u
    M=fmpq_mat(n-1,n,[a[k+i+j]-a[k+i+j-1] for i in range(1,n) for j in range(n)])
    R,rank=M.rref()
    if rank<n-1: return None
    # free column
    piv=[]; r=0
    for c in range(n):
        if r<rank and R[r,c]!=0: piv.append(c); r+=1
    free=[c for c in range(n) if c not in piv][0]
    u=[fmpq(0)]*n; u[free]=fmpq(1)
    for i,c in enumerate(piv): u[c]=-R[i,free]
    s=sum(u)
    if s==0: return 'S0'
    return [x/s for x in u]
for n in [8,12,16,24,32,48,64]:
    Ns=[]; over=0; tot=0
    for k in range(0,min(600,30*n)):
        w=weights(n,k)
        if w is None or w=='S0': continue
        N=float(sum(-x for x in w if x<0)); Ns.append(N); tot+=1
        if N>=1/3: over+=1
    Ns.sort()
    print(n,tot,'median N %.3g'%Ns[len(Ns)//2],'90%% %.3g'%Ns[int(.9*len(Ns))],'max %.3g'%Ns[-1],'frac N>=1/3: %.3f'%(over/tot),flush=True)
