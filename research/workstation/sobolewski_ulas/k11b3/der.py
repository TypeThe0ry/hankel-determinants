from sympy import *
x,r,D,b,W,s,sp,th0,th1,mu=symbols('x r Delta beta W s sp th0 th1 mu')
c=2
def F(lam_sig,thq1,bet,Dl,Wp,rp):
    return x+2*mu-3-mu**2/2*lam_sig+thq1+(bet-mu**2/c*Dl-2*mu/c*Wp)/(rp+1)
# rho'=2
K=1+3*sp
Ph=lambda X: X+1-2*s+th1+(b-2*D-2*W)/(r+1)
v2=F(1, th1+2-Rational(3,2)*sp, (b+2*D*r-2*W)/(r+1), -1/K, (W-c*D*r)/(K*(r+1)), -D*r/(K*(r+1)))
v2=v2.subs(s,sp-D)
N2gen=lambda m: None
for m,N in [(2,3*(r+1)*(1-sp)*(2+3*sp)+5*D*r*(2+3*sp)+2*K*b-4*(2+3*sp)*W),(1,(15*sp+7)*D*r-(12*sp+6)*W+(6*sp+2)*b+(r+1)*(2-9*sp**2))]:
    paper=x+th1+N/(2*(K*(r+1)-D*r))
    print('rho2 mu',m, simplify(v2.subs(mu,m)-paper))
# rho'=0
K0=1+3*s
th1u=2+s/2-2*s+th1+(b-2*D-2*W)/(r+1)
v0=F(3*s/K0, th1u, (b*r+2*D+2*W)/(r+1), 1/K0, W/D+c, K0*(r+1)/D)
v0=v0.subs(th1, th0-b)
for m,N in [(2,(15*s+10)*D+(12*s+8)*W+2*K0*b*r+3*(r+1)*(3*s+2)*(s-1)),(1,(15*s+7)*D+(12*s+6)*W+(6*s+2)*b*r+(r+1)*(9*s**2-2))]:
    paper=x+th0-N/(2*(D+K0*(r+1)))
    print('rho0 mu',m, simplify(v0.subs(mu,m)-paper))
