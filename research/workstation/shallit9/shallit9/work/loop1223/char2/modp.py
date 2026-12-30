import itertools, sys
from flint import fq_default_ctx, nmod_poly
p=int(sys.argv[1]); K=fq_default_ctx(p,13); g=K.gen()
def tri(j):
    X=nmod_poly([0,1],p); one=nmod_poly([1],p)
    v=[nmod_poly([1],p),nmod_poly([2],p),nmod_poly([3],p)]
    for i in range(j):
        y=X**(2**i); v=[(y-one)*v[0]+v[1], v[2]-v[0], y*v[1]]
    return v
def rank(j,e,alpha):
    b=2**j; D,E,F=tri(j); apow=[K(1)]
    for _ in range(e+2): apow.append(apow[-1]*alpha)
    rows=[]
    for ex in itertools.product(range(e+1),repeat=3):
        if sum(ex)!=e: continue
        f=D**ex[0]*E**ex[1]*F**ex[2]; c=[int(t) for t in f.coeffs()]
        row=[K(0)]*b
        for i,t in enumerate(c):
            if t: row[i%b]+=K(t)*apow[i//b]
        rows.append(row)
    L=len(rows); r=0
    for c in range(b):
        piv=next((k for k in range(r,L) if rows[k][c]!=0),None)
        if piv is None: continue
        rows[r],rows[piv]=rows[piv],rows[r]; iv=rows[r][c]**-1; rows[r]=[x*iv for x in rows[r]]
        for k in range(L):
            if k!=r and rows[k][c]!=0:
                f=rows[k][c]; rows[k]=[x-f*y for x,y in zip(rows[k],rows[r])]
        r+=1
        if r==L: break
    return L,r
alpha=g+K(1)
for j in (3,4,5,6):
    print(p,j,[rank(j,e,alpha) for e in range(1,10)],flush=True)
