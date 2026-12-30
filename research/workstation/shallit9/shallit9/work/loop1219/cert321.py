# independent check of r321 template certificates: degree-e monomials in D,N,M independent in Q(x) over Q(x^b)
import sys
from flint import nmod_poly, nmod_mat
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
P=(1<<61)-1
def run(b,e,t0):
    j=b.bit_length()-1
    tiles={}
    for i in (1,2,3,4):
        w=[i]
        for _ in range(j): w=sig(w)
        tiles[i]=w
    def g(i): return nmod_poly(list(reversed(tiles[i])),P)   # first symbol at exponent b-1
    g1,g2,g3,g4=g(1),g(2),g(3),g(4)
    D=g2-g1; N=g3-g1-2*D; M=g4-g1-3*D
    mod=nmod_poly([P-t0]+[0]*(b-1)+[1],P)
    D,N,M=D%mod,N%mod,M%mod
    layer={(0,0,0):nmod_poly([1],P)}
    for d in range(e):
        new={}
        for (a,bb,c),f in layer.items():
            for k,(h,key) in enumerate(((D,(a+1,bb,c)),(N,(a,bb+1,c)),(M,(a,bb,c+1)))):
                if key not in new: new[key]=(f*h)%mod
        layer=new
    L=len(layer)
    rows=[]
    for key in sorted(layer):
        co=layer[key].coeffs(); co=[int(x) for x in co]+[0]*(b-len(co))
        rows.append(co)
    r=nmod_mat(L,b,[x for rw in rows for x in rw],P).rank()
    # duplicate-nuisance control: replace M by N
    return L,r
for b,e in ((16,4),(256,21),(2048,62)):
    for t0 in (2,12345):
        L,r=run(b,e,t0)
        print('b',b,'e',e,'t0',t0,'monomials L',L,'rank',r,'independent' if r==L else 'DEPENDENT',flush=True)
