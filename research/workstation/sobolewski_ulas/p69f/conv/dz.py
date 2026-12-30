import flint,sys
b,a,N=map(int,sys.argv[1:4])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
cs=[c(s) for s in range(2*N)]
D='0123456789abcdef'
def rep(n):
    s=''
    while n: s=D[n%b]+s; n//=b
    return s or '0'
Z=[]
for n in range(1,N+1):
    z=all(flint.nmod_mat(n,n,[cs[i+j] for i in range(n) for j in range(n)],p).det()==0 for p in (1000000007,998244353))
    if z: Z.append(rep(n-1))
print(b,a,len(Z),' '.join(Z))
