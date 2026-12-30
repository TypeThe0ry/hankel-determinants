import sympy as sp
mu,x=sp.symbols('mu x')
th1,b,s,D,dl,r,W=sp.symbols('thp beta s Delta delta r W')
# ---- q=3u+2 : level-u (H2,W1) variables, s1 = sigma1_{u+1}
s1=sp.Symbol('sp')
rho=1/dl; t=1/(2*dl*r); s0=s1-D; th=th1+b; nu2=D/dl; gnu=W/(2*dl*r)
Phih=rho+2*t
Pi=(rho*th1+2*th*t+(rho+2*t)-2*rho*s0-4*t*s1-4*gnu)/Phih
thA=th1+2-sp.Rational(3,2)*s1; thB=Pi+1+s1/2
eps=-(1+3*s1)/nu2; sig3=3*s1/(1+3*s1); tau=Phih/2; cet=2*eps*tau
# kappa/nu = g/nu - 1 = gnu/nu2 - 1
kn=gnu/nu2-1
P=(thA+(x+2*mu-3)-mu**2/2 + cet*(thB+(x+2*mu-3)-mu**2/2*sig3) + 2*mu*kn)
Phi=1+cet
V2=sp.factor(sp.simplify(P/Phi-x-th1))
print('q=3u+2: V-thhat_{u+1} =',V2)
# ---- q=3u
K0=1+3*s; g2=dl*D; R=2*dl*(r+1)
Pi=1-2*s+th1+(b-2*D-2*W)/(r+1)
thA=Pi+1+s/2; thB=th1+b+2-sp.Rational(3,2)*s; sig3=3*s/K0
P=R*thA+2*(g2/K0)*thB+((x+2*mu-3)-mu**2/2*sig3)*R+2*(g2/K0)*(x+2*mu-3-mu**2/2)-2*mu*(dl*W)/K0-2*mu*2*g2/K0
Phi=R+2*g2/K0
V0=sp.factor(sp.simplify(P/Phi-x-(th1+b)))
print('q=3u: V-thhat_u =',V0)
import pickle; pickle.dump((V2,V0),open('Vmu.pkl','wb'))
