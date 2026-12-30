import sympy as sp
th1,b,s,D,dl,r,W,x=sp.symbols('thp beta s Delta delta r W x')
K0=1+3*s
g2=dl*D
R=2*dl*(r+1)
Pi=1-2*s+th1+(b-2*D-2*W)/(r+1)
thA=Pi+1+s/2
thB=th1+b+2-sp.Rational(3,2)*s
sig3=3*s/K0
P=R*thA+2*(g2/K0)*thB+((x+1)-2*sig3)*R+2*(g2/K0)*(x-1)-4*(dl*W)/K0-8*g2/K0
Phi=R+2*g2/K0
V=sp.factor(sp.simplify(P/Phi-x))
print(V)
V1=sp.factor(sp.simplify(P/Phi-x-thA))
print('V-thA =',V1)
