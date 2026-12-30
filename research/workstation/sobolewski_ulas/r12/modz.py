import sys, flint
b=int(sys.argv[1]); a=int(sys.argv[2]); N=int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
cs=[c(m) for m in range(2*N)]
ps=[p for p in range(2,80) if all(p%d for d in range(2,p))]
for p in ps:
    z=[]
    for n in range(2,N+1):
        if flint.nmod_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)],p).det()==0:
            z.append(n)
            if len(z)>8: break
    print(p,z,flush=True)
