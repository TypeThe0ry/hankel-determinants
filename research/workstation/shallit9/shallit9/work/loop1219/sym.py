import sys; sys.path.insert(0,'.')
from h import seq
from flint import fmpz_mpoly_ctx, Ordering
ctx=fmpz_mpoly_ctx.get(('x1','x2','x3','x4'),Ordering.lex)
X=ctx.gens()
a=seq(4000)
def det(M):
    n=len(M); M=[r[:] for r in M]; prev=ctx.from_dict({(0,0,0,0):1}); sign=1
    for i in range(n-1):
        if M[i][i]==0:
            for r in range(i+1,n):
                if M[r][i]!=0: M[i],M[r]=M[r],M[i]; sign=-sign; break
            else: return ctx.from_dict({})
        for r in range(i+1,n):
            for c in range(i+1,n):
                M[r][c]=(M[r][c]*M[i][i]-M[r][i]*M[i][c])
                q,rem=divmod(M[r][c],prev); M[r][c]=q
        prev=M[i][i]
    return M[n-1][n-1]*sign
def P(n,k): return det([[X[a[k+i+j]-1] for j in range(n)] for i in range(n)])
import itertools
N=int(sys.argv[1])
for n in range(2,N+1):
    seen=set(); stats=[]
    for k in range(24*n+64):
        w=tuple(a[k:k+2*n-1])
        if w in seen: continue
        seen.add(w)
        p=P(n,k); d=p.to_dict()
        # lex-extreme monomials for all 24 variable orders
        ext=set()
        for perm in itertools.permutations(range(4)):
            for sgn in (1,-1):
                m=max(d,key=lambda e: tuple(sgn*e[i] for i in perm)); ext.add(m)
        cs=[abs(int(d[m])) for m in ext]
        stats.append((len(d),min(cs),sum(1 for c in cs if c==1),len(ext)))
    print(n,'windows',len(stats),'min over windows of [#lex-extreme monomials with coeff ±1]:',min(s[2] for s in stats),' max min-coef:',max(s[1] for s in stats),flush=True)
