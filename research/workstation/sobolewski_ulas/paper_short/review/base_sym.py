import sympy as sp
from common import *
w=sp.symbols('w0:4')
def s(m):
    return sum(w[j] for j in range(4) if (m>>j)&1)
for n in (2,3,4):
    H=sp.Matrix(n,n,lambda i,j:s(i+j)).det()
    G=sp.Matrix(n,n,lambda i,j:(s(i+j+1)-s(i+j)) if j<n-1 else 1).det()
    D=data(n);K=D['K'];r=D['r']
    u=[(w[k+r[k]]-2**r[k]*w[k])/sp.Integer(2)**(r[k]-1) for k in range(K+1)]
    C=sp.prod([e*sp.Integer(2)**x for e,x in D['c']])
    Gf=C*sp.prod([u[k]**D['E'][k] for k in range(K+1)])
    Hf=(-1)**n*C*sum(w[k]**2*u[k]**(D['E'][k]-1)*sp.prod([u[i]**D['E'][i] for i in range(K+1) if i!=k]) for k in range(K+1))
    print(n, sp.expand(H-Hf)==0, sp.expand(G-Gf)==0, sp.factor(G), D['c'],D['E'])
