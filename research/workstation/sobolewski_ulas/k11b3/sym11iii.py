import sympy as sp, pickle
V2,V0=pickle.load(open('Vmu.pkl','rb'))
mu=sp.Symbol('mu'); tau,a=sp.symbols('tau a'); tp=tau+a
th1,b,s,D,dl,r,W,s1=sp.symbols('thp beta s Delta delta r W sp')
sub2={r:-(1+tau)/(1+tp), D:a/((1+tau)*(1+tp)), b:-a/2, W:-a/(1+tp), s1:tp/(1+tp)}
print('q=3u+2, u=3p+2: V-thhat_{u+1} =', sp.factor(sp.simplify(V2.subs(sub2))))
sub0={r:-(1+tau)/(1+tp), D:a/((1+tau)*(1+tp)), b:-a/2, W:-a/(1+tp), s:tau/(1+tau)}
print('q=3u, u=3p+2: V-thhat_u =', sp.factor(sp.simplify(V0.subs(sub0))))
