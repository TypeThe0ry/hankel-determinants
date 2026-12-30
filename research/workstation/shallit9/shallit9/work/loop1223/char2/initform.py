import itertools
from flint import nmod_poly, nmod_mat
def tri(j,v0):
    X=nmod_poly([0,1],2); one=nmod_poly([1],2); z=0*one
    v=[nmod_poly([t],2) for t in v0]
    for i in range(j):
        y=X**(2**i)
        v=[(y+one)*v[0]+v[1], v[0]+v[2], y*v[1]]
    return v
def ranks(j,e,v0):
    b=2**j; D,E,F=tri(j,v0); rows_lo=[]; rows_hi=[]
    for ex in itertools.product(range(e+1),repeat=3):
        if sum(ex)!=e: continue
        f=D**ex[0]*E**ex[1]*F**ex[2]
        c=[int(t) for t in f.coeffs()]+[0]*b
        rows_lo.append(c[:b])
        if f==0: rows_hi.append([0]*b); continue
        Q=f.degree()//b
        rows_hi.append((c[Q*b:Q*b+b]+[0]*b)[:b])
    L=len(rows_lo)
    rk=lambda R: nmod_mat(L,b,[t for r in R for t in r],2).rank()
    return L,rk(rows_lo),rk(rows_hi)
for j in (3,4,5,6,7):
    print(j,[ranks(j,e,(1,0,0)) for e in range(1,9)])
