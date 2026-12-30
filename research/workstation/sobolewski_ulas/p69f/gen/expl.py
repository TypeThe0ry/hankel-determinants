import flint,sys
b,a,N=map(int,sys.argv[1:4])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
cs=[c(s) for s in range(2*N)]
Z=set(n for n in range(1,N+1) if all(flint.nmod_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)],p).det()==0 for p in (1000000007,998244353)))
s_=min(a,b-1-a); I=set(range(s_+2,b-2-s_)); B=set([s_+1,b-2-s_]) if 2*s_<=b-3 else set()
expl={1}
for n in range(2,N+1):
    m=n-1; mp,e=divmod(m,b)
    ds=[]; t=m
    while t: ds.append(t%b); t//=b
    if 1<=ds[-1]<=a-2 or (a>=2 and a+2<=ds[-1]<=b-3) or any(d in I for d in ds): expl.add(n)
    elif e in B and (mp+1) in expl: expl.add(n)
D='0123456789abc'
def rep(n):
    s=''
    while n: s=D[n%b]+s; n//=b
    return s or '0'
print(b,a,'zeros',len(Z),'explained',len(expl&Z),'bad',len(expl-Z))
print('unexplained:',' '.join(rep(n-1) for n in sorted(Z-expl))[:600])
