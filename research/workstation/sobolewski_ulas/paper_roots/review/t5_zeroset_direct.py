# Direct check (determinants mod p, no run formula) of zero sets n<=NMAX for a few non-E algebraic t,
# compared with the prediction "composition of n-1 is a power of one primitive composition".
import sys
from flint import nmod_mat, nmod_poly
NMAX=int(sys.argv[1])
def comp_of(n):
    b=bin(n-1)[2:][::-1]; c=[];r=1
    for i in range(1,len(b)):
        if b[i]==b[i-1]: r+=1
        else: c.append(r); r=1
    c.append(r); return tuple(c)
def prim(c):
    k=len(c)
    for d in range(1,k+1):
        if k%d==0 and c==c[:d]*(k//d): return c[:d]
def roots_mod(co,p):
    f=nmod_poly(co,p); return [int(r) for r,e in f.roots()]
def S(v,r,p):
    s=0;j=0;pw=1
    while v:
        if v&1: s=(s+pw)%p
        v>>=1; pw=pw*r%p
    return s
polys={'t^2+2t+2':[2,2,1],'t^3+3t^2+2t+2':[2,2,3,1],'t^3+2t^2+2t+2':[2,2,2,1],'t^2+t+2':[2,1,1]}
for name,co in polys.items():
    res=[]
    for p in [1000003,998244353,1000000007,1000033,1000037,1000039]:
        rs=roots_mod(co,p)
        if rs: res.append((p,rs[0]))
        if len(res)==2: break
    zs=None
    for p,r in res:
        Z=set()
        for n in range(2,NMAX+1):
            M=nmod_mat(n,n,[S(i+j,r,p) for i in range(n) for j in range(n)],p)
            if M.det()==0: Z.add(n)
        zs=Z if zs is None else zs&Z
    prims={prim(comp_of(n)) for n in zs}
    print(name,'primes',[p for p,_ in res],'zeros n<=%d:'%NMAX,sorted(zs)[:12],'... count',len(zs),'primitive compositions (low end first):',prims)
    if len(prims)==1:
        d=prims.pop(); pred={n for n in range(2,NMAX+1) if prim(comp_of(n))==d}
        print('   matches prediction exactly:',pred==zs)
