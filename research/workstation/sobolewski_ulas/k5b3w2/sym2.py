import sympy as sp
th,sg,s1p,s1u,rho,x=sp.symbols('theta sigma s1p s1u rho x',real=True)
c=2
nu2=rho*(s1p-s1u)           # nu^2
nu=sp.sqrt(nu2)
kap=1/(th+1-sg/2)
tp=2*sg+s1p; tq=2*sg+s1u
thA=th+1+(s1p-sg)/2         # theta2_{q+1}
thB=th+1+(s1u-sg)/2         # theta2_q
s0=kap/(1+kap*s1p/c)
hq_over_hA=(kap*nu2/(c+kap*s1p)-rho)/c
TqA=hq_over_hA*thA/thB      # T_q/T_{q+1}
delta=1/(rho-nu2/(1+tp))
g=nu/(1+tp)*delta
gam_over_TA=thA*s0/c*nu
s1q=tq/(1+tq)
lam=x-1-s1q/2
num=thA+lam+c*delta*TqA*(thB+lam)-2*g*gam_over_TA-g**2*TqA
den=1+c*delta*TqA
expr=sp.simplify(num/den)
print('P/Phi =',sp.factor(sp.simplify(expr)))
print('minus guess:',sp.simplify(expr-(th+1+sp.Rational(3,2)*(1-sg)+x-sp.Rational(5,2))))
print('den =',sp.factor(sp.simplify(den)))
print('delta=',sp.factor(sp.simplify(delta)),' TqA=',sp.factor(sp.simplify(TqA)))
