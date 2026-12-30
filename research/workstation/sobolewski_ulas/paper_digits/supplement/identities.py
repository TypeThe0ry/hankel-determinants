"""Symbolic part of the proofs (sympy).  For base b and digit a, and each residue rho, computes
  delta_{bq+rho}, tau_{bq+rho}   (Proposition D-step)   and   det Z, w^T adj(Z) w   (Proposition H-step)
as polynomials in d0=delta_q, t0=tau_q, d1=delta_{q+1}, t1=tau_{q+1}, up to the factor det(P)^(q+1),
using the compression lemma  det X = det(P)^(q+1) det(W)^m det(M),  M = [[I+al*K*P^-1, be*K*P^-1[:,T]],[be*P^-1[T,:], ga*P^-1[T,T]]],
with W = D_{q+1}, al = 1^T W^-1 1 = t1/d1, ga = e^T W^-1 e = d0/d1, be^2 = al*ga - t0/d1.
Usage: python identities.py b a"""
import sympy as sp, sys
al,be,ga=sp.symbols('alpha beta gamma'); d0,t0,d1,t1,x,y=sp.symbols('d0 t0 d1 t1 x y')
def detM(P,K,T):
    m=P.shape[0]; Pi=P.inv(); KP=K*Pi; t=len(T)
    M=sp.zeros(m+t,m+t)
    for i in range(m):
        for j in range(m): M[i,j]=(1 if i==j else 0)+al*KP[i,j]
        for jj,j in enumerate(T): M[i,m+jj]=be*KP[i,j]
    for ii,i in enumerate(T):
        for j in range(m): M[m+ii,j]=be*Pi[i,j]
        for jj,j in enumerate(T): M[m+ii,m+jj]=ga*Pi[i,j]
    return sp.expand(M.det())
def to_inv(expr,m):
    e=sp.expand(expr); B2=sp.Symbol('B2')
    e=sp.expand(e.subs(be**2,B2)); assert not e.has(be)
    e=e.subs({B2:al*ga-t0/d1}).subs({ga:d0/d1, al:t1/d1})
    r=sp.factor(sp.simplify(e*d1**m)); assert sp.fraction(sp.together(r))[1].free_symbols==set(), r
    return r
def data(b,a):
    h=lambda s: 1 if s%b==a else 0
    def kap(s):
        if s<=b-2: return h(s+1)-h(s)
        if s==b-1: return -h(b-1)
        return h(s-b+1)-h(s-b)
    PD=sp.Matrix(b,b,lambda r,s:1 if r+s==b-1 else 0); KD=sp.Matrix(b,b,lambda r,s:kap(r+s))
    m=b-1
    PZ=sp.Matrix(m,m,lambda i,j:(1 if i+j+2==b else 0)-(1 if i+j+2==b+1 else 0))
    KZ=sp.Matrix(m,m,lambda i,j:h(i+j+2)-2*h(i+j+1)+h(i+j))
    w=sp.Matrix([h(r)-h(r-1) for r in range(1,b)])
    return PD,KD,PZ,KZ,w
if __name__=='__main__':
    b,a=int(sys.argv[1]),int(sys.argv[2]); PD,KD,PZ,KZ,w=data(b,a)
    print('b=%d a=%d  det P_D=%s  det P_Z=%s'%(b,a,PD.det(),PZ.det()))
    print('K_D =',KD.tolist()); print('P_Z =',PZ.tolist()); print('K_Z =',KZ.tolist()); print('w =',list(w))
    for rho in range(b):
        T=[r for r in range(b) if r>=rho]; TZ=[r-1 for r in range(1,b) if r>=rho]
        dd=to_inv(detM(PD,KD,T),b); ss=to_inv(detM(PD,KD+sp.ones(b,b),T),b); tt=sp.factor(ss-dd)
        dz=to_inv(detM(PZ,KZ,TZ),b-1); wz=sp.factor(to_inv(detM(PZ,KZ+w*w.T,TZ),b-1)-dz)
        sub={d0:x*t0,d1:y*t1}
        print('rho=%d'%rho)
        print('   delta =',dd); print('   tau   =',tt)
        print('   detZ  =',dz); print('   wadjZw=',wz)
        print('   x_new =',sp.factor(sp.simplify((dd/tt).subs(sub))) if tt!=0 else 'tau=0', '   inc =',sp.factor(sp.simplify((-wz/dz).subs(sub))) if dz!=0 else 'detZ=0')
