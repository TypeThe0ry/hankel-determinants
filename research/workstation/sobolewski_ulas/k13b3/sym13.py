from sympy import *
x,r,D,b,W,s,sp,t2,th0,th1,mu,tau,taup=symbols('x r Delta beta W s sp t2 th0 th1 mu tau taup')
L=1+2*s+t2; Lp=1+2*sp+t2
# rho'=1
br1=(Lp*b+(Lp/2+mu)*D*r-(Lp+mu)*W+mu**2/2*(r+1))/(Lp*(r+1)-D*r)
v1=x+2*mu-3-mu**2/2+th1+1+(t2-sp)/2+br1
# rho'=0
th5q1=1+t2/2-s/2+th1+(b-D/2-W)/(r+1)
ND=D*(b*r+D/2+W)/(r+1)-mu**2*D/(2*L)-mu*W-mu*D
v0=x+2*mu-3-mu**2/2*(1-1/L)+th5q1+ND/(L*(r+1)+D)
v0=v0.subs(th1,th0-b)
for m in [1,2]:
    e0=factor(simplify(v0.subs(mu,m)-x-th0)); print('rho0 mu',m,':',e0)
    print('   num',collect(expand(numer(together(e0))),[b,W,D]))
    print('   den',factor(denom(together(e0))))
# u=3p+2 closed forms: r=-(1+tau)/(1+taup), D=a/((1+tau)(1+taup)), b=-a/2, W=-a/(1+taup), sp=taup/(1+taup), s=tau/(1+tau)
a=taup-tau
sub={r:-(1+tau)/(1+taup),D:a/((1+tau)*(1+taup)),b:-a/2,W:-a/(1+taup),sp:taup/(1+taup),s:tau/(1+tau)}
for m in [1,2]:
    c1=factor(simplify((v1.subs(mu,m)-x-th1).subs(sub))); print('3p+2 rho1 mu',m, c1)
    c0=factor(simplify((v0.subs(mu,m)-x-th0).subs(sub))); print('3p+2 rho0 mu',m, c0)
