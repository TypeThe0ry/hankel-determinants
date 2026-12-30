import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b,QS=int(sys.argv[1]),[int(x) for x in sys.argv[2].split(',')]
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def nu(m):
    c=0
    while m%b==0: m//=b;c+=1
    return c
def dS(n,f):
    if n<=0: return (1,0)
    M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
    return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
def G(q):
    if q==0: return 1
    return int(fmpz_mat(q+1,q+1,[(1+nu(i+j+1) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
def g(q):  # det[ s(i+j) (i<=q, j<q) | 1 ]
    if q==0: return 1
    return int(fmpz_mat(q+1,q+1,[(s(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
for q in QS:
    base={}
    for m in (q,q+1):
        h,T=dS(m,lambda x:s(x+1)); H,S=dS(m,s); D,Sw=dS(m,lambda x:1+nu(x+1)); D1,S1=dS(m,lambda x:1+nu(x+2))
        base.update({'h%d'%(m-q):h,'T%d'%(m-q):T,'H%d'%(m-q):H,'S%d'%(m-q):S,'D%d'%(m-q):D,'Sw%d'%(m-q):Sw,'D1_%d'%(m-q):D1,'G%d'%(m-q):G(m),'g%d'%(m-q):g(m)})
    print('q=%d'%q,{k:v for k,v in base.items()})
    for rho in range(b):
        n=b*q+rho
        if n==0: continue
        h,T=dS(n,lambda x:s(x+1))
        # strip powers of (b-1)
        def strip(x):
            e=0
            while x and x%(b-1)==0 and b>2: x//=(b-1); e+=1
            return x,e
        print('   rho=%d n=%d h=%s T=%s'%(rho,n,strip(h),strip(T)))
