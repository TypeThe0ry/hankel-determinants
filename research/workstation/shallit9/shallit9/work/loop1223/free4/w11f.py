import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
import flint
ctx=flint.fmpz_mpoly_ctx.get(('v1','v2','v3','v4'),'lex')
V=ctx.gens()
a=seq(400); n,k=11,189
w=a[k:k+2*n-1]
M=[[V[w[i+j]-1] for j in range(n)] for i in range(n)]
# determinant by fraction-free Bareiss over the polynomial ring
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
D=bareiss(M)
print('terms',len(D),'deg',D.total_degree())
c,fs=D.factor()
print('factors',[(f.total_degree(),e,len(f)) for f,e in fs],'content',c)
print('at 1234',D(1,2,3,4),'at 3456',D(3,4,5,6))
