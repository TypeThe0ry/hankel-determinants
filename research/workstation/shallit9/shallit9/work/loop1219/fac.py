import sys,random; sys.path.insert(0,'.')
from h import seq
from flint import fmpz_poly, fmpz_mat, nmod_poly, fmpz
from collections import Counter
a=seq(6000); random.seed(1)
primes=[p for p in range(17,4000,8) if all(p%q for q in range(3,int(p**.5)+1,2))][:25]  # p = 1 mod 8
def uni(w,n,v0,v1):
    # det of Hankel with x_c = v0[c]+t*v1[c], via interpolation at n+1 points
    pts=list(range(-(n//2),n//2+2))[:n+1]
    vals=[int(fmpz_mat(n,n,[v0[w[i+j]-1]+t*v1[w[i+j]-1] for i in range(n) for j in range(n)]).det()) for t in pts]
    # Lagrange via flint rational interpolation
    from flint import fmpq_poly, fmpq
    P=fmpq_poly([0])
    for i,ti in enumerate(pts):
        num=fmpq_poly([1]); den=1
        for j,tj in enumerate(pts):
            if i!=j: num*=fmpq_poly([-tj,1]); den*=(ti-tj)
        P+=num*fmpq(vals[i],den)
    return fmpz_poly([int(c) for c in P.coeffs()]) if P.denom()==1 else None
shape=Counter(); notabs=[]; red=[]
for n in range(2,13):
    seen=set()
    for k in range(24*n+64):
        w=tuple(a[k:k+2*n-1])
        if w in seen: continue
        seen.add(w)
        v0=[random.randint(-50,50) for _ in range(4)]; v1=[random.randint(-50,50) for _ in range(4)]
        f=uni(w,n,v0,v1)
        c,fs=f.factor()
        degs=tuple(sorted(g.degree() for g,e in fs for _ in range(e)))
        shape[(n,degs)]+=1
        if len(degs)>1: red.append((n,k,degs,w[:n-1]==w[n:]))
        else:
            ok=False
            for p in primes:
                if int(f[n])%p==0: continue
                fp=nmod_poly([int(x)%p for x in f.coeffs()],p)
                cc,ff=fp.factor()
                if len(ff)==1 and ff[0][1]==1: ok=True;break
            if not ok: notabs.append((n,k))
for key in sorted(shape): print(key,shape[key])
print('reducible over Q (n,k,degrees,periodic?):',red)
print('irreducible over Q but no p=1 mod 8 certificate of irreducibility over Q(zeta_8):',len(notabs),notabs[:20])
