# Screening for the count c(m) of digit a in base b:  d(m)=c(m+1)-c(m), D_q=[d(i+j)]_{q x q},
# delta_q=det D_q, tau_q=1^T adj(D_q) 1, H_n=[c(i+j)], S_n=1^T adj(H_n) 1.
# Tests the block-circulant step  det(D_{bq}+cU) = +- (delta_q+b c tau_q) * F(delta_q,tau_q),
# F(x,y)=prod_{zeta^b=1, zeta!=1} (x+zeta^a(1-zeta) y).
import sys
from flint import fmpz_mat, fmpz
import sympy as sp
b,a,QMAX=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dt(M):  # det and 1^T adj 1 = det(M+U)-det(M)
    n=M.nrows(); D=M.det(); U=fmpz_mat(n,n,[1]*(n*n)); return int(D), int((M+U).det())-int(D)
x,y,z=sp.symbols('x y z')
Phi=sp.Poly(sum(z**i for i in range(b)),z)
F=sp.Poly(sp.resultant(Phi.as_expr(), x+z**a*(1-z)*y, z),x,y)
if F.LC()<0: F=-F
print('F =',F.as_expr())
Fl=sp.lambdify((x,y),F.as_expr())
dl={0:(1,0)}
for q in range(1,b*QMAX+1):
    dl[q]=dt(fmpz_mat(q,q,[d(i+j) for i in range(q) for j in range(q)]))
bad=[]
for q in range(1,QMAX+1):
    de,ta=dl[q]; D,T=dl[b*q]
    f=Fl(de,ta)
    # det(D_{bq}+cU)=D+cT should be +-(de+b c ta) f
    ok=(abs(D)==abs(de*f) and abs(T)==abs(b*ta*f) and (D*b*ta*f==T*de*f))
    if not ok: bad.append(q)
print('circulant step failures q<=%d:'%QMAX,bad)
print('q: delta tau ratio  (first 26)')
for q in range(1,27): print(q,dl[q][0],dl[q][1], (dl[q][0]/dl[q][1] if dl[q][1] else None))
zt=[q for q in range(1,b*QMAX+1) if dl[q][1]==0]; zd=[q for q in range(1,b*QMAX+1) if dl[q][0]==0]
print('tau=0 at',zt[:40]); print('delta=0 at',zd[:40])
NM=b*QMAX
zh=[];zs=[]
for n in range(1,NM+1):
    D,T=dt(fmpz_mat(n,n,[c(i+j) for i in range(n) for j in range(n)]))
    if D==0: zh.append(n)
    if T==0: zs.append(n)
print('det H_n=0 at',zh[:60]); print('S_n=0 at',zs[:60])
