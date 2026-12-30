from sympy import *
K,mu=symbols('K mu',positive=True)
M=4-3/K
f=2*mu-3-mu**2/2*(1-1/M)+(K/2+2/K-2-mu**2/(2*M)-mu*(2-K))/(M*K+1)
Mp=4-3/K
g=2*mu-3-mu**2/2+(2-K/2-2/K+mu**2/(2*Mp)+mu*(1-2/K)/Mp)/(1+1/(K*Mp))
for name,e in (('f',f),('g',g)):
    for m in (1,2):
        ee=simplify(e.subs(mu,m)); print(name,m,factor(ee))
        vals=[ee.subs(K,Rational(k,100)) for k in range(100,401)]
        print('   min on [1,4]:',float(min(vals)),' max:',float(max(vals)))
