# H(n,t)=det[S(i+j,t)] by evaluation at integer points + interpolation; factor; 2-adic Newton slopes
import flint, sys
from fractions import Fraction as F
from flint import fmpz_mat, fmpq_poly, fmpz_poly, fmpq
N=int(sys.argv[1])
def S(v,t):
    s=0;j=0
    while v:
        if v&1: s+=t**j
        v>>=1;j+=1
    return s
def v2(x):
    k=0
    while x%2==0: x//=2;k+=1
    return k
def slopes(c):
    pts=[(i,v2(x)) for i,x in enumerate(c) if x!=0]
    hull=[]
    for p in pts:
        while len(hull)>=2 and (hull[-1][1]-hull[-2][1])*(p[0]-hull[-2][0]) >= (p[1]-hull[-2][1])*(hull[-1][0]-hull[-2][0]): hull.pop()
        hull.append(p)
    return {F(y0-y1,x1-x0) for (x0,y0),(x1,y1) in zip(hull,hull[1:])}
bad=0; allsl=set(); lin=set(); badc=0
for n in range(2,N+1):
    K=(n-1).bit_length()  # positions 0..2n-2 -> bits of 2n-2
    deg=n*(2*n-2).bit_length()+2
    xs=list(range(-(deg//2)-1,deg-deg//2+1))
    ys=[fmpz_mat(n,n,[S(i+j,x) for i in range(n) for j in range(n)]).det() for x in xs]
    # Newton divided differences
    cs=[fmpq(int(y)) for y in ys]; m=len(xs)
    for j in range(1,m):
        for i in range(m-1,j-1,-1):
            cs[i]=(cs[i]-cs[i-1])/(xs[i]-xs[i-j])
    P=fmpq_poly([cs[-1]])
    for i in range(m-2,-1,-1):
        P=P*fmpq_poly([-xs[i],1])+cs[i]
    Z=P.numer()
    c,fl=Z.factor()
    for f,e in fl:
        if f.degree()<1 or f==fmpz_poly([0,1]): continue
        cf=[int(a) for a in f.coeffs()]
        if f.degree()==1: lin.add(-cf[0]//cf[1])
        c0=abs(cf[0])
        if c0==0 or c0&(c0-1) or abs(cf[-1])!=1 or c0>2**f.degree(): badc+=1; print('BADC',n,f)
        s=slopes(cf); allsl|=s
        if any(not(x==0 or x==F(1,2) or x==1) for x in s): bad+=1; print('BAD',n,f,s)
    if n%5==0: print('n',n,'deg',Z.degree(),'bad',bad,sorted(allsl),flush=True)
print('done: slope violations',bad,'; constant-term/monic violations',badc,'; rational roots other than 0:',sorted(lin))
