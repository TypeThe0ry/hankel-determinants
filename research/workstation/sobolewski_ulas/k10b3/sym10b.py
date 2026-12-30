import sympy as sp
ns={}
exec(open('sym10.py').read().split("V=sp.simplify")[0],ns)
rho,t,s,s1,th,th1,nu,g,x=[ns[k] for k in ('rho','t','s','s1','th','th1','nu','g','x')]
V=sp.together(ns['PP']-x)
num,den=sp.fraction(V)
num=sp.expand(num); den=sp.expand(den)
th1_,b,S1,D,dl,r,W=sp.symbols('thp beta sp Delta delta r W')
X=sp.Symbol('X')  # X = g*nu
num2=sp.expand(num).subs(g, X/nu)
den2=den.subs(g,X/nu)
sub={rho:1/dl, t:1/(2*dl*r), s:s1-D, th:th1+b, X:W/(2*dl*r)}
n3=sp.expand(sp.expand(num2).subs(nu**2,D/dl).subs(sub)); d3=sp.expand(sp.expand(den2).subs(nu**2,D/dl).subs(sub))
print('nu left?',n3.has(nu),d3.has(nu))
Vn=sp.factor(sp.together(n3/d3))
print(Vn)
