import sympy as sp
thu,dl,r,De,om,su,s1u,x,L=sp.symbols('theta_u delta r Delta omega sigma_u s1u x L',real=True)
R=sp.Rational
num=(R(3,2)*De**2*dl**2*s1u + De**2*dl**2*thu + De**2*dl**2*x - De**2*dl**2 + 3*De*dl**2*r*s1u**2 + R(3,2)*De*dl**2*r*s1u*su + 2*De*dl**2*r*s1u*thu + 2*De*dl**2*r*s1u*x - De*dl**2*r*s1u/2 + De*dl**2*r*su*thu + De*dl**2*r*su*x - De*dl**2*r*su + De*dl**2*r*thu + De*dl**2*r*x + De*dl**2*r + 3*De*dl**2*s1u**2 + R(3,2)*De*dl**2*s1u*su + 2*De*dl**2*s1u*thu + 2*De*dl**2*s1u*x - De*dl**2*s1u/2 + De*dl**2*su*thu + De*dl**2*su*x - De*dl**2*su + De*dl**2*thu + De*dl**2*x + De*dl**2 - 2*De*dl*om - om**2*s1u - om**2*su/2 - om**2/2)
Lx=1+su+2*s1u
den=De*dl**2*(De+(r+1)*Lx)
rest=sp.expand(num-den*(thu+x))
print(sp.factor(rest))
print(sp.collect(sp.expand(rest/(De*dl**2)),[om,r]))
