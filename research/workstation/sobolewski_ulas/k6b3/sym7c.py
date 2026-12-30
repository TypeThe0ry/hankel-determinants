import sympy as sp
th,dl,r,De,w,L,s1,x=sp.symbols('theta delta r Delta w L s1 x')
beta=w**2/(2*dl**2*De*r)
E=De+(r+1)*L
lhs=(x+1)+(th-beta+sp.Rational(3,2)*s1)-2*(L-1)/L+(w**2*(L+De)/(2*dl**2*De*r)-2*De/L-2*w/dl)/E
F=2*(r+1)-2*w/dl-w**2*L/(2*De*dl**2)
rhs=th+sp.Rational(3,2)*s1+(x-1)+F/E
print(sp.simplify(lhs-rhs))
