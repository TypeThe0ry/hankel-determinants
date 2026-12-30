import sympy as sp
thu,dl,r,De,om,su,s1u,x=sp.symbols('theta_u delta r Delta omega sigma_u s1u x',real=True)
c=2
g=sp.sqrt(dl*De); gam=om/g
TA=c*dl*r; thA=thu-om**2/(c*dl**2*De*r); hA=thA*TA; hu=thu
su1=su+De
# level q=3u (H^(3)), q+1=3u+1
th3q=thu+sp.Rational(3,2)*s1u
th3A=thA+sp.Rational(3,2)*s1u
detS=hA+sp.Rational(3,2)*s1u*TA
Xll=(hu+sp.Rational(3,2)*s1u*1)/detS          # h3_q/h3_{q+1}
gam3_over_hA=gam/detS                          # gamma3_q/h3_{q+1}
v=g/dl                                         # G_u/D_{u+1}
Kp=1+su1+2*s1u
Wll=1/dl - v**2/Kp
delta3=1/Wll
g3=(v/Kp)*delta3
sig2q=(su+2*s1u)/(1+su+2*s1u)                  # sigma2_{3u}
lam=x+1-2*sig2q
mu=2
tau=Xll*th3A/th3q                               # T_q/T_{q+1}
num=th3A+lam+c*delta3*tau*(th3q+lam)-2*mu*g3*gam3_over_hA*th3A-mu**2*g3**2*tau
den=1+c*delta3*tau
expr=sp.simplify(num/den)
print('P/Phi =',sp.simplify(expr))
r3=sp.simplify(1/(c*delta3*tau)); print('r3 =',sp.factor(r3))
print('delta3 =',sp.factor(sp.simplify(delta3)))
# Pmpos-type bracket pieces
beta=sp.simplify(th3q-th3A); print('beta=',sp.factor(beta))
om3=sp.simplify(g3*gam3_over_hA*th3A/tau)   # omega3/T_{q+1}^2 * ... : g3*gam3*T_q = g3*(gam3/hA)*hA*T_q ; /T_{q+1}^2 -> g3*(gam3/hA)*thA*tau
print('omega3/T_{q+1}^2 =',sp.factor(sp.simplify(g3*gam3_over_hA*th3A*tau)))
