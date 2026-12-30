# Check Schubr's run formula symbolically: H(n,t)*D = (-1)^n Gt(n,t)*N  in Z[t], and factor Gt.
import sys; sys.path.insert(0,'.')
from common import *
from flint import fmpz_poly
N0=int(sys.argv[1])
bad=0; badG=0
for n in range(2,N0+1):
    h=H(n); g=Gt(n); Nu,Du=Ufrac(n)
    if h*Du != (-1)**n * g * Nu: bad+=1; print('RUN FORMULA FAIL',n)
    # every irreducible factor of Gt must vanish only on E: t, or divide some t^l-2^l
    c,fl=g.factor()
    for f,e in fl:
        if f==T: continue
        ok=any((T**l-2**l)%f==0 for l in range(1,2*n+2)) if f.coeffs()[-1] in (1,-1) else False
        if not ok: badG+=1; print('Gt factor outside E',n,f)
    print(n,'deg H',h.degree(),'deg Gt',g.degree(),'content Gt',c,flush=True)
print('run formula failures',bad,'Gt factors outside E',badG)
