exec(open('k10.py').read().split("bad=0")[0])
F['H2']=lambda i,j:s(i+j+2)
import sympy as sp
ns={}
exec(open('sym10.py').read().split("V=sp.simplify")[0],ns)
syms=[ns[k] for k in ('rho','t','s','s1','th','th1','nu','g','x')]
Ex=ns['PP']-ns['x']
R=lambda z: sp.Rational(int(z.p),int(z.q)) if hasattr(z,'p') else sp.Integer(z)
Vf=lambda *a: Ex.subs(dict(zip(syms,[R(v) for v in a])))
for u in range(0,30):
    q=3*u+2
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    if not(D1u and D1v and G1): continue
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    if not (Tu and Tv): print(u,'T2 zero',Tu,Tv); continue
    P,Phi=P4(q,0)
    val=Vf(q_(D1u,D1v),q_(Tu,Tv),q_(S1u,D1u),q_(S1v,D1v),q_(hu,Tu),q_(hv,Tv),q_(G1,D1v),q_(gh,Tv),0)
    print(u, q_(P,Phi), val, R(q_(P,Phi))==sp.nsimplify(val))
