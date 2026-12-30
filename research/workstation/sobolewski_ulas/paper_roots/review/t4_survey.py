# Independent re-implementation of the survey: numerators of U_c for all primitive compositions |c|<=L,
# drop cyclotomic factors and factors vanishing on E; check no factor is shared by two primitive compositions.
import sys; sys.path.insert(0,'.')
from common import T
from flint import fmpz_poly
L=int(sys.argv[1])
den={l:T**l-2**l for l in range(1,L+1)}
Dl={0:fmpz_poly([1])}
for l in range(1,L+1): Dl[l]=Dl[l-1]*den[l]
Eprod=Dl[L]
def comps(n):
    if n==0: yield (); return
    for a in range(1,n+1):
        for r in comps(n-a): yield (a,)+r
def primitive(c):
    k=len(c); return not any(k%d==0 and c==c[:d]*(k//d) for d in range(1,k))
seen={}; shared=0; nf=0; slopebad=0
from fractions import Fraction as Fr
from common import root_vals, v2
for tot in range(1,L+1):
    for c in comps(tot):
        if not primitive(c): continue
        lam=[]
        for r in c: lam+=list(range(r,0,-1))
        M=max(lam); D=Dl[M]
        N=fmpz_poly([0])
        for i,l in enumerate(lam): N+=T**i*2**(l-1)*(D//den[l])
        _,fl=N.factor()
        for f,e in fl:
            if f.degree()<1 or f.is_cyclotomic(): continue
            if Eprod % f == 0 and f.coeffs()[-1] in (1,-1): continue
            key=tuple(int(x) for x in f.coeffs())
            if key in seen and seen[key]!=c: shared+=1; print('SHARED',key,seen[key],c)
            seen.setdefault(key,c); nf+=1
            co=list(key); rv=root_vals(co); k=v2(co[0]) if co[0] else None
            if co[0]==0 or abs(co[0])!=2**k or abs(co[-1])!=1 or not set(rv)<={Fr(0),Fr(1,2),Fr(1)}: slopebad+=1; print('BAD',c,key[:6],rv)
    print('L',tot,'distinct factors so far',len(seen),'shared',shared,flush=True)
print('done L=%d: distinct factors %d, factor occurrences %d, shared %d, const/monic/slope violations %d'%(L,len(seen),nf,shared,slopebad))
