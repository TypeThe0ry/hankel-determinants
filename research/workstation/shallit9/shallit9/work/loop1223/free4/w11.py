import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
import sympy as sp
v=sp.symbols('v1:5'); a=seq(400); n,k=11,189
w=a[k:k+2*n-1]
D=sp.Matrix(n,n,lambda i,j: v[w[i+j]-1]).det(method='berkowitz')
P=sp.factor_list(sp.expand(D))
print([ (sp.Poly(f,*v).total_degree(),e) for f,e in P[1]], 'const',P[0])
print('value at 1234:',D.subs(dict(zip(v,(1,2,3,4)))),' at 3456:',D.subs(dict(zip(v,(3,4,5,6)))))
