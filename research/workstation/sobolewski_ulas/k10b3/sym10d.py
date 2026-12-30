import sympy as sp
tau,a,thp=sp.symbols('tau a thp')
tp=tau+a
r=-(1+tau)/(1+tp); D=a/((1+tau)*(1+tp)); beta=-a/2; W=-a/(1+tp); s1=tp/(1+tp); K=1+3*s1
Num=3*(r+1)*(1-s1)*(2+3*s1)+5*D*r*(2+3*s1)+2*K*beta-4*(2+3*s1)*W
Den=2*(K*(r+1)-D*r)
print(sp.factor(sp.simplify(Num/Den)))
# also q=3u case for u=3p+2
s=tau/(1+tau)
K0=1+3*s
ns={}; exec(open('sym10c.py').read().split("V=sp.factor")[0],ns)
E0=ns['P']/ns['Phi']-ns['x']-ns['thA']
E1=E0.subs({ns['th1']:thp,ns['b']:beta,ns['s']:s,ns['D']:D,ns['r']:r,ns['W']:W})
dl=sp.Symbol('delta')
print('q=3u, V-thA:',sp.factor(sp.simplify(E1)))
