import sys, sympy as sp
sys.argv=[sys.argv[0],sys.argv[1],str(int(sys.argv[1])-3),'10']
src=open('fastrec.py').read().split("def c(m):")[0]
exec(src)
d,t,dp,tp=sp.symbols('d t dp tp')
def P(fitres):
    c,dx,dy=fitres
    return sp.factor(sum(sp.Rational(c[i][j].numerator,c[i][j].denominator)*d**i*t**(dx-i)*dp**j*tp**(dy-j) for i in range(dx+1) for j in range(dy+1)))
for rho in range(b):
    A,A1,C,C1=tabs[rho]
    a0=P(A); b0=sp.factor(P(A1)-a0); c0=P(C); e0=sp.factor(P(C1)-c0)
    print('rho',rho,'| A',a0,'| B',b0,'| C',c0,'| E',e0)
