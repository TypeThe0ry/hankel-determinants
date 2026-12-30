# symbolic Hankel H_n^psi(k) for all windows; factor over Z; evaluate at psi=(1,2,3,4)
import sys, sympy as sp
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/tools')
from seq import term
x=sp.symbols('x1:5')
N=int(sys.argv[1])
u=[term(i) for i in range(1<<14)]
def windows(n):
    L=2*n-1; return sorted(set(tuple(u[k:k+L]) for k in range(len(u)-L)))
res={}
for n in range(1,N+1):
    ws=windows(n); facs={}
    for w in ws:
        M=sp.Matrix(n,n,lambda i,j:x[w[i+j]-1])
        d=sp.factor_list(M.det(method='berkowitz'))
        key=tuple(sorted((str(sp.expand(f)),m) for f,m in d[1]))
        facs.setdefault(key,0); facs[key]+=1
    irr={}
    for key in facs:
        for f,m in key:
            e=sp.sympify(f); irr[f]=(sp.Poly(e,*x).total_degree(), e.subs(dict(zip(x,(1,2,3,4)))))
    print(f"n={n} windows={len(ws)} distinct factorization-types={len(facs)} irreducibles={len(irr)}",flush=True)
    for f,(dg,v) in sorted(irr.items(),key=lambda t:t[1][0]):
        print(f"   deg{dg} val@(1,2,3,4)={v}  {f[:90]}",flush=True)
