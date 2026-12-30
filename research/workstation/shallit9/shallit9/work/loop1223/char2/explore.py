from flint import nmod_poly
X=nmod_poly([0,1],2); one=nmod_poly([1],2)
def A(y): return [[y+one,one,0*one],[one,0*one,one],[0*one,y,0*one]]
def step(v,i):
    y=X**(2**i); M=A(y)
    return [sum((M[r][c]*v[c] for c in range(3)),0*one) for r in range(3)]
for v0 in ([1,0,0],[1,1,0],[0,1,0],[0,0,1]):
    v=[nmod_poly([t],2) for t in v0]
    print('v0',v0)
    for i in range(6):
        v=step(v,i)
        print(' ',i+1,[ (p.degree(), p.factor()[1]) if p!=0 else 0 for p in v])
