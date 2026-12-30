# Test Proposition (residue conditions) 2-adically, via slope-0 residual polynomials over F_2.
# (a): residues of the valuation-0 roots t of f are roots of P_a = sum_k X^{q_k}.
# (b): for valuation-1/2 roots t, u=2/t^2 is a unit and ubar is a root of P_b = X+...+X^{q_1}.
import sys, pickle, itertools; sys.path.insert(0,'.')
from common import *
from flint import nmod_poly, fmpz_poly
from fractions import Fraction as Fr
def slope0_residual(co):
    pts=[(i,v2(c)) for i,c in enumerate(co) if c!=0]
    # lower hull
    hull=[]
    for p in pts:
        while len(hull)>=2 and (hull[-1][1]-hull[-2][1])*(p[0]-hull[-2][0]) >= (p[1]-hull[-2][1])*(hull[-1][0]-hull[-2][0]): hull.pop()
        hull.append(p)
    for (x1,y1),(x2,y2) in zip(hull,hull[1:]):
        if y1==y2:
            R=[ (co[i]>>y1)&1 if co[i]!=0 and v2(co[i])==y1 else 0 for i in range(x1,x2+1)]
            return nmod_poly(R,2)
    return None
def divides_rad(R,P):
    if R is None: return True
    _,fl=R.factor()
    return all(P % g == 0 for g,e in fl)
def u_poly(co):
    d=len(co)-1
    A=fmpz_poly(co[0::2]); B=fmpz_poly(co[1::2])
    X=fmpz_poly([0,1])
    F=A*A-X*B*B
    a=[int(x) for x in F.coeffs()]+[0]*(d+1-len(F.coeffs()))
    return [a[d-j]*2**(d-j) for j in range(d+1)]  # coefficient of X^j in X^d F(2/X)
def qs_from_comp(c):  # c from least significant end
    return list(itertools.accumulate(c))
def comp_of(n):
    b=bin(n-1)[2:][::-1]; c=[];r=1
    for i in range(1,len(b)):
        if b[i]==b[i-1]: r+=1
        else: c.append(r); r=1
    c.append(r); return c
def inE(f,L=64):
    return f==T or any((T**l-2**l)%f==0 for l in range(1,L))
def check(f,c):
    co=[int(x) for x in f.coeffs()]
    q=qs_from_comp(c)
    Pa=nmod_poly([0]*(max(q)+1),2)
    Pa=sum((nmod_poly([0]*qk+[1],2) for qk in q), nmod_poly([0],2))
    Pb=nmod_poly([0]+[1]*q[0],2)
    ra=divides_rad(slope0_residual(co),Pa)
    rb=divides_rad(slope0_residual(u_poly(co)),Pb)
    return ra,rb
nchk=0; fails=0
# (1) factors of H(n,t), n<=44
Hs=pickle.load(open(sys.argv[1],'rb'))
for n,co in Hs.items():
    h=fmpz_poly(co); _,fl=h.factor()
    for f,e in fl:
        if f.is_cyclotomic() or inE(f): continue
        ra,rb=check(f,comp_of(n)); nchk+=1
        if not(ra and rb): fails+=1; print('FAIL H',n,comp_of(n),f,ra,rb)
print('H factors checked',nchk,'fails',fails)
# (2) numerators of U_c for all primitive compositions with |c|<=L
L=int(sys.argv[2]); n2=0
def comps(n):
    if n==0: yield (); return
    for a in range(1,n+1):
        for r in comps(n-a): yield (a,)+r
for tot in range(1,L+1):
    for c in comps(tot):
        # U_c directly from depths
        lam=[]
        for r in c: lam+= list(range(r,0,-1))
        Lm=max(lam); D=fmpz_poly([1])
        for l in range(1,Lm+1): D*=T**l-2**l
        N=sum((T**i*2**(l-1)*(D//(T**l-2**l)) for i,l in enumerate(lam)),fmpz_poly([0]))
        _,fl=N.factor()
        for f,e in fl:
            if f.degree()<1 or f.is_cyclotomic() or inE(f): continue
            ra,rb=check(f,list(c)); n2+=1
            if not(ra and rb): fails+=1; print('FAIL comp',c,f,ra,rb)
print('composition factors checked',n2,'total fails',fails)
