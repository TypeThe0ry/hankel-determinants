# Symbolic proof machinery: X = (P(x)W + V K V^T) restricted by deleting the last coordinate of the classes in T.
# det X = (-1)^{|T|} det(P)^{q+1} Dl^m det(I+al K P^-1) det(-E^T A^-1 E), with E^T A^-1 E computed by Woodbury.
import sympy as sp
al,be,ga,Dl=sp.symbols('alpha beta gamma Delta')
d0,t0,d1,t1=sp.symbols('d0 t0 d1 t1')
def R(P,K,T):
    m=P.shape[0]; Pi=P.inv(); I=sp.eye(m)
    F=(I+al*K*Pi)
    if not T: return sp.factor(F.det())
    PT=Pi.extract(T,list(range(m))); PTT=Pi.extract(T,T); PcT=Pi.extract(list(range(m)),T)
    EAE=ga*PTT-be**2*PT*F.inv()*K*PcT
    return sp.factor(sp.simplify(F.det()*(-EAE).det()))
def to_inv(expr,m):
    # Dl^m * expr in terms of d0,t0,d1,t1 :  ga=d0/d1, al=t1/d1, be^2=al*ga - t0/d1, Dl=d1
    e=sp.expand(expr)
    e=e.subs(be**2, sp.Symbol('B2'))
    assert not e.has(be), 'odd power of beta'
    e=e.subs({sp.Symbol('B2'):(t1/d1)*(d0/d1)-t0/d1, ga:d0/d1, al:t1/d1})
    return sp.factor(sp.simplify(e*d1**m))
