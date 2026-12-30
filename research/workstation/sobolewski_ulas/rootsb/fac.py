import sys, flint
from flint import fmpz_mat, fmpq_poly, fmpq
N=int(sys.argv[1]); B=int(sys.argv[2])
def S(v,t):
    s=0;j=0
    while v: s+=(v%B)*t**j; v//=B; j+=1
    return s
def H(n):
    import numpy
    deg=n*len(numpy.base_repr(2*n-2,B))+2
    xs=list(range(-(deg//2)-1,deg-deg//2+1))
    ys=[fmpz_mat(n,n,[S(i+j,x) for i in range(n) for j in range(n)]).det() for x in xs]
    cs=[fmpq(int(y)) for y in ys]; m=len(xs)
    for j in range(1,m):
        for i in range(m-1,j-1,-1): cs[i]=(cs[i]-cs[i-1])/(xs[i]-xs[i-j])
    P=fmpq_poly([cs[-1]])
    for i in range(m-2,-1,-1): P=P*fmpq_poly([-xs[i],1])+cs[i]
    return P.numer()
for n in range(2,N+1):
    P=H(n); c,fl=P.factor()
    print(n, P.degree(), c, ' '.join('(%s)^%d'%(f,e) for f,e in fl))
