# rank of degree-e monomials in D,E,F (level j tiles) at the specialization x^b = 0 (orig) and reversed x^b=0
import sys
from flint import nmod_poly, nmod_mat
P=(1<<61)-1
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
def rank(b,e,rev):
    j=b.bit_length()-1; t={i:[i] for i in (1,2,3,4)}
    for _ in range(j): t={i:sig(t[i]) for i in t}
    g=lambda i: nmod_poly(t[i] if rev else list(reversed(t[i])),P)
    D=g(2)-g(1);E=g(3)-g(1);F=g(4)-g(1)
    def tr(p): return nmod_poly(p.coeffs()[:b],P)
    layer={(0,0,0):nmod_poly([1],P)}
    for d in range(e):
        new={}
        for (a,bb,c),f in layer.items():
            for h,key in ((D,(a+1,bb,c)),(E,(a,bb+1,c)),(F,(a,bb,c+1))):
                if key not in new: new[key]=tr(f*h)
        layer=new
    rows=[]
    for k in sorted(layer):
        co=[int(x) for x in layer[k].coeffs()]+[0]*b; rows+= co[:b]
    L=len(layer); return L,nmod_mat(L,b,rows,P).rank()
for b,e in ((16,4),(32,6),(64,9),(128,14),(256,21)):
    print(b,e,rank(b,e,False),rank(b,e,True),flush=True)
