import sympy as sp
t=sp.symbols('t')
def rho(u):
    r=[1]
    for i in range(1,len(u)): r.append(r[-1]+1 if u[i]==u[i-1] else 1)
    return r
def Q(u):
    r=rho(u)
    B=sum(sp.Integer(2)**r[i]*t**(-i)/(t**r[i]-2**r[i]) for i in range(len(u)))
    num,den=sp.fraction(sp.together(B))
    return sp.factor(num), sp.factor(den)
for u in ['10','110','100','1100','1000','1110','11000','11100','10100','11010']:
    print(u, rho(u), Q(u))
# all-runs-length-2 contribution
a=2/(t-2)+4/(t*(t**2-4)); print("pair contrib", sp.factor(a))
print(sp.factor_list(t**3+3*t**2+2*t+2, modulus=3), sp.Poly(t**3+3*t**2+2*t+2).is_irreducible)
