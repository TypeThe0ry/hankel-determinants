import sys
b,a,QMAX=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
from flint import fmpz_mat, fmpq_mat, fmpq
from fractions import Fraction as Fr
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dt(q,f):
    if q==0: return (1,0)
    M=fmpz_mat(q,q,[f(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D, int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
N=b*QMAX+b
DT=[dt(q,d) for q in range(QMAX+3)]
HS=[dt(n,c) for n in range(N+1)]
th={n:Fr(HS[n][0],HS[n][1]) for n in range(1,N+1) if HS[n][1]!=0}
x={q:Fr(DT[q][0],DT[q][1]) for q in range(1,QMAX+3)}
for rho in range(b):
    for sh in (0,1):
        for deg in (1,2,3,4):
            rows=[]
            for q in range(1,QMAX+1):
                n=b*q+rho; n0=-(-n//b)
                if n not in th or n0 not in th: continue
                inc=th[n]-th[n0]; X=x[q+sh]
                rows.append([X**i for i in range(deg+1)]+[-inc*X**i for i in range(deg+1)])
            if len(rows)<2*deg+4: continue
            import sympy as sp
            A=sp.Matrix([[sp.Rational(t.numerator,t.denominator) for t in r] for r in rows])
            ns=A.nullspace()
            if len(ns)==1:
                v=list(ns[0]); 
                print('rho=%d level q+%d deg %d: inc = P/Q, P coeffs (x^0..)'%(rho,sh,deg),[str(t) for t in v[:deg+1]],'Q',[str(t) for t in v[deg+1:]]); break
            elif len(ns)>1: break
if b==4:
    def v3(t):
        n,dn=t.numerator,t.denominator;k=0
        if n==0: return 99
        while n%3==0:n//=3;k+=1
        while dn%3==0:dn//=3;k-=1
        return k
    print('theta<0 at',[n for n in sorted(th) if th[n]<0][:40])
    print('theta=0 at',[n for n in sorted(th) if th[n]==0][:40])
    print('min theta n>=2',min((th[n],n) for n in th if n>=2), 'max',max((th[n],n) for n in th))
    print([(n,str(th[n]),v3(th[n])) for n in range(1,41)])
    print('x residues: ',[(q, 'inf' if v3(x[q])<0 else int(x[q].numerator*pow(x[q].denominator,-1,3)%3), float(x[q])) for q in range(1,30)])
