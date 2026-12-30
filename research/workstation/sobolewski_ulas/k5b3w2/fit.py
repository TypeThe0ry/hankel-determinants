import sys
exec(open('lvl2.py').read().split('for u in')[0])
import sympy as sp
off=int(sys.argv[1])  # 0 -> q=3u, 1 -> q=3u+1
rows=[];rhs=[]
for u in (2,6,8,18,20,24,26,54,56,60,62,72,74):
    q=3*u+off
    v,t=Pphi(q)
    d,s0_=DS(W0,u); e,es=DS(W0,u+1); g=bord(W0,u)
    hA,TA=DS(H1,u+1); hB,TB=DS(H1,u); gm=gam(H1,u)
    P1=(d*hA+2*e*hB+((1-3+0)*d-fmpq(s0_,2))*TA+2*((-1)*e-fmpq(es,2))*TB-2*g*gm)/(d*TA+2*e*TB)
    dl=fmpq(e,d); gg=fmpq(g,d); r=fmpq(TA,2*dl*TB); Dl=gg*gg/dl; om=gg*gm*TB
    XD=-Dl/(2*(r+1)); XO=-om/(dl*TB*TB*(r+1))
    feats=[1,sg(W0,u),sg(W0,u+1),sg(W1,u),sg(W1,u+1),sg(W1,q),sg(W1,q+1),sg(W2,q),XD,XO]
    rows.append([sp.Rational(int(f.p),int(f.q)) if hasattr(f,'p') else sp.Rational(f) for f in feats])
    y=v-P1; rhs.append(sp.Rational(int(y.p),int(y.q)))
    print('u',u,flush=True)
A=sp.Matrix(rows); bb=sp.Matrix(rhs)
sol=A.gauss_jordan_solve(bb)
print(sol[0].T, 'free', sol[1].T if sol[1] else None)
