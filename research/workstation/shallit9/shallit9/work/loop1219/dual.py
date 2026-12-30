import sys; sys.path.insert(0,'.')
from h import *
from flint import fmpq_mat, fmpq, fmpz
a=seq(1<<12)
for j in (3,4,5):
    p=2**j; u=a[p:2*p]
    S=fmpq_mat(p,p,[u[(x+y)%p] for x in range(p) for y in range(p)]); Si=S.inv(); dS=S.det()
    g=[Si[0,m] for m in range(p)]   # S^{-1}_{xy} depends on (x+y) mod p ?
    hank_ok=all(Si[x,y]==g[(x+y)%p] for x in range(p) for y in range(p))
    den=1
    for x in g: den=int(fmpz(den).lcm(x.q)) if hasattr(fmpz(den),'lcm') else den
    import math
    den=1
    for x in g: den=den*int(x.q)//math.gcd(den,int(x.q))
    G=[int(x*den) for x in g]
    print('j',j,'S^-1 is Hankel-circulant:',hank_ok,'det S',dS,'common denominator',den,'=',end=' ')
    d=den; f=[]
    for q in (2,3,5,7,11,13):
        while d%q==0: d//=q; f.append(q)
    print(f,'*',d); print('  den*g =',G)
    # duality check: H_{p-r}(p+s) = +- det S * det(g_{c+i+j})
    ok=True
    for r in range(1,min(p,7)):
        for s in range(0,2*r+2):
            n=p-r; H=hank(a,n,p+s).det()
            # complementary rows/cols: rows x in [s? ...]
            found=False
            for c in range(p):
                D=fmpq_mat(r,r,[g[(c+x+y)%p] for x in range(r) for y in range(r)]).det()
                if D*dS==H or D*dS==-H: found=True; break
            ok&=found
    print('  duality H_{p-r}(p+s)=±detS·H_r(g;c) holds for r<7:',ok)
