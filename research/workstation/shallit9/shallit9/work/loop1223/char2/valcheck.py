from flint import nmod_poly
def tri(j,v0=(1,0,0)):
    X=nmod_poly([0,1],2); one=nmod_poly([1],2)
    v=[nmod_poly([t],2) for t in v0]
    for i in range(j):
        y=X**(2**i); v=[(y+one)*v[0]+v[1], v[0]+v[2], y*v[1]]
    return v
def val(p,c):  # valuation at x=c (c in {0,1})
    if p==0: return 10**9
    q=p.compose(nmod_poly([c,1],2)) if c else p
    co=[int(t) for t in q.coeffs()]
    return next(i for i,t in enumerate(co) if t)
def echelon_vals(vs,c):
    vs=[v for v in vs]; out=[]
    while vs:
        vs=[v for v in vs if v!=0]
        if not vs: break
        vs.sort(key=lambda p: val(p,c)); p=vs[0]; out.append(val(p,c))
        vs=[q+p if val(q,c)==val(p,c) else q for q in vs[1:]]
    return out
for j in range(2,13):
    T=tri(j); b=2**j
    print(j,b,'x=0',echelon_vals(T,0),'x=1',echelon_vals(T,1))
