import sys, pickle, time, collections
from flint import fmpz_mpoly_ctx, Ordering
ctx=fmpz_mpoly_ctx.get(('c1','c2','c3','c4'),'lex') if hasattr(fmpz_mpoly_ctx,'get') else None
c=ctx.gens()
def bareiss(M,n):
    M=[r[:] for r in M]; prev=ctx.from_dict({(0,0,0,0):1}) if hasattr(ctx,'from_dict') else None
    sign=1
    for k in range(n-1):
        if M[k][k]==0:
            sw=None
            for i in range(k+1,n):
                if M[i][k]!=0: sw=i;break
            if sw is None: return ctx.constant(0) if hasattr(ctx,'constant') else 0*c[0]
            M[k],M[sw]=M[sw],M[k]; sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n):
                M[i][j]=(M[i][j]*M[k][k]-M[i][k]*M[k][j])//prev
        prev=M[k][k]
    return sign*M[n-1][n-1]
d=pickle.load(open('data60.pkl','rb'))
out={}
NS=int(sys.argv[1])
for n in range(2,NS+1):
    t=time.time(); stats=collections.Counter(); red=[]
    for k,w,h in d[n]:
        M=[[c[w[i+j]-1] for j in range(n)] for i in range(n)]
        P=bareiss(M,n)
        cont,fac=P.factor()
        degs=tuple(sorted((f.total_degree() if hasattr(f,'total_degree') else 0, e) for f,e in fac))
        out[(n,k)]=(w,str(P) if n<=7 else None,degs,int(cont))
        stats[degs]+=1
    print(n,len(d[n]),round(time.time()-t,1),dict(stats.most_common(6)),flush=True)
pickle.dump(out,open('symb.pkl','wb'))
