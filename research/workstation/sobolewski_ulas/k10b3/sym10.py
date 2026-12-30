import sympy as sp
rho,t,s,s1,th,th1,nu,g,x=sp.symbols('rho t s sp th thp nu g x')
Phih=rho+2*t
Pi=(rho*th1+2*th*t+(rho+2*t)-2*rho*s-4*t*s1-4*nu*g)/Phih   # P^(2,2)_u(0)/Phi
thA=th1+2-sp.Rational(3,2)*s1
thB=Pi+1+s1/2
eps=-(1+3*s1)/nu**2
sig3=3*s1/(1+3*s1)
kap=g-nu
tau=Phih/2
cet=2*eps*tau
PP=(thA+x-1+cet*(thB+x+1-2*sig3)+4*kap/nu)/(1+cet)
V=sp.simplify(sp.together(PP-x))
num,den=sp.fraction(sp.factor(V))
print('num=',sp.factor(num)); print('den=',sp.factor(den))
# substitute relations nu^2=rho(s1-s), g^2=t(th-thp): eliminate rho and t
V2=sp.simplify(V.subs({rho:nu**2/(s1-s), t:g**2/(th-th1)}))
print(sp.factor(V2))
