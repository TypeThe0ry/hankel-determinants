import sympy as sp
D,Dp,T0,T1,g,G=sp.symbols('D Dp T0 T1 gamma G',nonzero=True)
c=2
r=D*T1/(c*Dp*T0); Dl=G**2/(D*Dp); be=g**2/(T0*T1); Yr1=G*g/(c*Dp*T0)  # Y*(r+1)
z=D*g/T0
chk={
 '(1,0)': (r*be+2*Dl+4*Yr1) - (z+2*G)**2/(2*D*Dp),
 '(1,2)': (be+2*r*Dl-4*Yr1) - (G*T1-g*Dp)**2/(T0*T1*Dp**2),
 '(2,0)': (r*be+Dl/2+2*Yr1) - (z+G)**2/(2*D*Dp),
 '(2,1)': (be+r*Dl/2-2*Yr1) - (G*T1-2*g*Dp)**2/(4*T0*T1*Dp**2),
}
for k,v in chk.items(): print(k, sp.simplify(v))
# beta' formulas from Lemma basic: verify beta'*(r+1) expressions from the level formulas
X1=r/(r+1); X2=1/(r+1); th0,th1,s0,s1,Y=sp.symbols('th0 th1 s0 s1 Y')
def basic(x,mu): return x+2*mu-3+X1*th1+X2*th0-sp.Rational(mu*mu,2)*(X1*s0+X2*s1)-2*mu*Y
sub={th0-th1:0}
# (1,0): beta' = th0+2-3/2 s0 - basic(1+s0/2,2)
e10=sp.simplify((th0+2-sp.Rational(3,2)*s0-basic(1+s0/2,2))*(r+1) - (r*(th0-th1)+2*(s1-s0)+4*Y*(r+1)))
e12=sp.simplify((basic(1+s1/2,2)-(th1+2-sp.Rational(3,2)*s1))*(r+1) - ((th0-th1)+2*r*(s1-s0)-4*Y*(r+1)))
# (2,0): theta_{3u}=th0+1+(sig^{(j+1)}_u - s0)/2 ; theta_{3u+1}=basic(2+t/2,1)
t=sp.symbols('t')
e20=sp.simplify((th0+1+(t-s0)/2-basic(2+t/2,1))*(r+1) - (r*(th0-th1)+(s1-s0)/2+2*Y*(r+1)))
e21=sp.simplify((basic(2+t/2,1)-(th1+1+(t-s1)/2))*(r+1) - ((th0-th1)+r*(s1-s0)/2-2*Y*(r+1)))
print('basic->beta\' forms:',e10,e12,e20,e21)
