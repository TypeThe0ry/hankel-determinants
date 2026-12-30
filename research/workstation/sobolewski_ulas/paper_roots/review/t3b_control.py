# Negative control for t3: pair each factor with a wrong composition and count detected failures.
import sys; sys.path.insert(0,'.')
sys.argv=['x','H_upto_44.pkl','0']
exec(open('t3_residues.py').read().split('nchk=0')[0])
import random; random.seed(1)
from flint import fmpz_poly
Hs=pickle.load(open('H_upto_44.pkl','rb'))
tot=fa=fb=0; hasb=0
for n,co in Hs.items():
    _,fl=fmpz_poly(co).factor()
    for f,e in fl:
        if f.is_cyclotomic() or inE(f): continue
        if slope0_residual(u_poly([int(x) for x in f.coeffs()])) is not None: hasb+=1
        for _ in range(5):
            c=[random.randint(1,4) for _ in range(random.randint(1,4))]
            if c==comp_of(n): continue
            ra,rb=check(f,c); tot+=1; fa+= (not ra); fb+=(not rb)
print('wrong-composition trials',tot,'(a) detected',fa,'(b) detected',fb,'; factors with val-1/2 roots',hasb)
