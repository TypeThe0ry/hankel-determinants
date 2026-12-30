import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
import flint
ctx=flint.fmpz_mpoly_ctx.get(('v1','v2','v3','v4'),'lex')
V=ctx.gens()
def bareiss(M):
    M=[r[:] for r in M]; n=len(M); prev=ctx.from_dict({(0,0,0,0):1}); sign=1
    for i in range(n-1):
        if M[i][i]==0:
            for r in range(i+1,n):
                if M[r][i]!=0: M[i],M[r]=M[r],M[i]; sign=-sign; break
        for r in range(i+1,n):
            for c in range(i+1,n):
                num=M[r][c]*M[i][i]-M[r][i]*M[i][c]
                q,rem=divmod(num,prev); assert rem==0
                M[r][c]=q
        prev=M[i][i]
    return sign*M[n-1][n-1]
from collections import Counter
a=seq(4000)
for n in range(10,13):
    seen=set(); st=Counter()
    for k in range(0,2000):
        w=tuple(a[k:k+2*n-1])
        if w in seen: continue
        seen.add(w)
        D=bareiss([[V[w[i+j]-1] for j in range(n)] for i in range(n)])
        c,fs=D.factor()
        st['irreducible' if len(fs)==1 and fs[0][1]==1 else 'reducible']+=1
        if not(len(fs)==1 and fs[0][1]==1) and n>=10: print('  ',[(str(f) if f.total_degree()<=1 else f.total_degree(),e) for f,e in fs])
    print(n,len(seen),dict(st),flush=True)
