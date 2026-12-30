from sympy import *
x,r,D,b,W,s,sp,t,th0,mu,tau,taup=symbols('x r Delta beta W s sp t th0 mu tau taup')
MM=1+s+2*t; Mp=1+sp+2*t
v=2*mu-3-mu**2/2*(1-1/MM)+Rational(3,2)*t-(MM*r*b+mu**2/(2*MM)*D+mu*W)/(MM*r+Mp)
a=taup-tau
sub={r:-(1+tau)/(1+taup),D:a/((1+tau)*(1+taup)),b:-a/2,W:-a/(1+taup),sp:taup/(1+taup),s:tau/(1+tau)}
import numpy as np
for m in [1,2]:
    e=factor(simplify(v.subs(mu,m).subs(sub))); print(m,e)
    f=lambdify((tau,taup,t),e)
    T,Tp,TT=np.meshgrid(np.linspace(0,3,61),np.linspace(0,3,61),np.linspace(0,1,21))
    val=f(T,Tp,TT); val=val[np.isfinite(val)]; print('min',val.min(),'max',val.max())
