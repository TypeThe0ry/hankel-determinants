def seq(N):
    r={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}
    w=[1]
    while len(w)<N: w=[y for c in w for y in r[c]]
    return w[:N]
import sympy as sp
from sympy.polys.matrices import DomainMatrix
t=sp.symbols('t1:5')
a=seq(4096)
def P(n,k):
    M=sp.Matrix(n,n,lambda i,j:t[a[k+i+j]-1])
    return DomainMatrix.from_Matrix(M).convert_to(sp.ZZ[t]).det().as_expr()
def show(n,k):
    p=P(n,k); f=sp.factor_list(p)
    print((n,k),'const',f[0],'factors:',[(str(g) if len(str(g))<70 else 'deg%d[%d terms]'%(sp.Poly(g,*t).total_degree(),len(sp.Poly(g,*t).terms())),e) for g,e in f[1]])
    return f
for n in range(2,8):
    for k in (0,1,5,12): show(n,k)
f=show(11,189)
for g,e in f[1]:
    print(' value at (1,2,3,4):',g.subs(dict(zip(t,(1,2,3,4)))),' at (3,4,5,6):',g.subs(dict(zip(t,(3,4,5,6)))))
