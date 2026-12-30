# Independent referee check for paper_q61 (exact arithmetic in Q(zeta_d)).
import flint, itertools, mpmath
from flint import fmpq_poly, fmpz_mat, fmpq
from sympy import cyclotomic_poly, Symbol, totient
X=Symbol('x')
class F:
    def __init__(s,d):
        s.d=d; s.P=fmpq_poly([int(c) for c in reversed(cyclotomic_poly(d,X).as_poly().all_coeffs())])
        s.z=fmpq_poly([0,1])%s.P
    def red(s,a): return a%s.P
    def inv(s,a):
        g,u,v=a.xgcd(s.P); assert g.degree()==0; return s.red(u/g[0])
    def pw(s,k): return s.red(s.z**(k% s.d))
def gamma(Fd,lam):  # 2^{lam-1}/(z^lam-2^lam)
    return Fd.red(fmpq_poly([2**(lam-1)])*Fd.inv(Fd.pw(lam)-fmpq_poly([2**lam])))
def depths(w):  # w string, w[0] most significant; return list of (position i, depth)
    K=len(w)-1; out=[]
    for i in range(K+1):  # position i -> char index K-i
        ci=K-i; lam=0; j=ci
        while j>=0 and w[j]==w[ci]: lam+=1; j-=1
        out.append((i,lam))
    return out
def Uw(Fd,w):
    s=fmpq_poly([0])
    for i,lam in depths(w): s=Fd.red(s+Fd.pw(i)*gamma(Fd,lam))
    return s
def V(Fd,M):
    s=fmpq_poly([0])
    for j in range(M): s=Fd.red(s+Fd.pw(j)*gamma(Fd,M-j))
    return s
bad=0
# 1) determinants at t=-1 vs U
def S(v,t): return sum(t**j for j in range(v.bit_length()) if v>>j&1)
F2=F(2)
for n in range(2,46):
    H=fmpz_mat([[S(i+j,-1) for j in range(n)] for i in range(n)]).det()
    u=Uw(F2,bin(n-1)[2:])
    if (H==0)!=(u==0): bad+=1; print("det mismatch",n)
print("det test t=-1 n<=45 done; zeros:",[n for n in range(2,46) if Uw(F2,bin(n-1)[2:])==0])
# 2) Lemma zero
def y(L,E): return 2**L*(2**L-1)*sum(2**(2*L*i) for i in range(E))
for d in range(2,10):
    Fd=F(d)
    for E in (d,2*d):
        for L in range(1,9):
            if L%d==0: continue
            if Uw(Fd,bin(y(L,E))[2:])!=0: bad+=1; print("zero fail",d,E,L)
for K in (1,3,5,9,15,21,25,27):
    for L in range(1,7):
        E=K*int(totient(K))
        if y(L,E)%K: bad+=1; print("div fail",K,L)
print("lemma zero done")
# 3) Lemma prod
cnt=0
for d in (2,3,4,5,6,7):
    Fd=F(d)
    for c in (3,5,7,9,11,13,15,25,27,45):
        l=c.bit_length(); tau=2**l-c
        Ct=Uw(Fd,'0'+format(tau,'0%db'%(l-1)))
        Uc1=Uw(Fd,bin(c-1)[2:])
        for E in (d,2*d):
            for L in range(l+2,l+2+2*d):
                if L%d==0: continue
                om=Fd.pw(L); A=fmpq_poly([0])
                for i in range(E): A=Fd.red(A+Fd.pw(L*(2*i+1)))
                kap=Fd.red(A*(om*Uc1+Ct))
                for m in range(0,4):
                    N=2**m*c*y(L,E)
                    lhs=Uw(Fd,bin(N)[2:])
                    rhs=Fd.red(Fd.pw(m)*(kap-Fd.pw(l)*V(Fd,L-l))+V(Fd,L+m))
                    cnt+=1
                    if lhs!=rhs: bad+=1; print("prod fail",d,c,E,L,m)
                    if lhs==0: print("zero product!",d,c,E,L,m)
print("lemma prod cases",cnt)
# 4) Lemma V numerically and psi_i
mpmath.mp.dps=40
for d in (2,3,5,6,8):
    z=mpmath.exp(2j*mpmath.pi/d)
    g=lambda lam:2**(lam-1)/(z**lam-2**lam)
    Delta=mpmath.nsum(lambda m:1/(2**m-z**m),[1,mpmath.inf])
    Psi=lambda u: mpmath.nsum(lambda k:u/(2**k-z**k*u),[1,mpmath.inf])
    for M in range(1,20):
        VM=sum(z**j*g(M-j) for j in range(M))
        f=-(1-z**M)/(2*(1-z))-z**M*Delta/2+Psi(z**M/mpmath.mpf(2)**M)/2
        if abs(VM-f)>mpmath.mpf(10)**-30: bad+=1; print("V fail",d,M)
    u=mpmath.mpf('0.7')*z
    ser=sum(u**i/(2**i*z**(1-i)-1) for i in range(1,200))
    if abs(ser-Psi(u))>1e-30: bad+=1; print("psi fail",d)
print("lemma V done")
# 5) main construction end-to-end, small b: b=3 (s=0,o=3), b=6 (s=1,o=3), b=10; pretend k0,k1
for d in (2,3):
    Fd=F(d)
    for (s,o) in ((0,3),(1,3),(1,5),(2,3)):
        for (k0,k1) in ((0,1),(1,2),(1,3)):
            K=o**k0; E=d*K*int(totient(K)); P=k1-k0; c=o**P
            for L in range(max(s*k0,c.bit_length()+2),max(s*k0,c.bit_length()+2)+3*d):
                if L%d!=1%d: continue
                yy=y(L,E); b=2**s*o
                assert yy%(2**(s*k0)*K)==0; x=yy//(2**(s*k0)*K); assert b**k0*x==yy
                u0=Uw(Fd,bin(b**k0*x)[2:]); u1=Uw(Fd,bin(b**k1*x)[2:])
                if u0!=0 or u1==0: bad+=1; print("construction fail",d,s,o,k0,k1,L,u0==0,u1==0)
print("construction done; total failures:",bad)
