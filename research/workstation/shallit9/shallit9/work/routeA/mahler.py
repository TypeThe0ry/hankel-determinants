# verify Mahler system V(x)=M(x)V(x^2), F=w(x).V(x^2); find minimal Mahler relation for F over Q(x)
import sympy as sp
from sympy import symbols, Matrix, Rational, eye, zeros
x=symbols('x')
s={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
N=1<<12
u=[1]
while len(u)<N:
    nu=[]
    for c in u: nu+=list(s[c])
    u=nu[:max(N,len(u))] if False else nu
    if len(u)>=N: break
u=u[:N]
# check fixed point
assert all(u[2*m]==s[u[m]][0] and u[2*m+1]==s[u[m]][1] for m in range(N//2))
f={1:1,2:2,3:1,4:3}; g={1:2,2:3,3:4,4:2}
# M: U_c(x)=sum_{f(d)=c}U_d(x^2)+x sum_{g(d)=c}U_d(x^2)
M=zeros(4,4)
for d in range(1,5):
    M[f[d]-1,d-1]+=1; M[g[d]-1,d-1]+=x
print("M=",M.tolist())
# numeric check as power series to degree N-1
def U(c): return [1 if u[m]==c else 0 for m in range(N)]
Ucoef=[U(c) for c in range(1,5)]
def sq(a): 
    r=[0]*N
    for i,v in enumerate(a):
        if 2*i<N: r[2*i]=v
    return r
for c in range(4):
    r=[0]*N
    for d in range(4):
        e=M[c,d]
        sd=sq(Ucoef[d])
        if e==1: r=[a+b for a,b in zip(r,sd)]
        elif e==x:
            r=[a+b for a,b in zip(r,[0]+sd[:-1])]
    assert r==Ucoef[c],c
print("Mahler system verified to degree",N)
w=Matrix([[1+2*x,2+3*x,1+4*x,3+2*x]])  # F(x)=w(x).V(x^2)
F=[u[i] for i in range(N)]
r=[0]*N
for d in range(4):
    sd=sq(Ucoef[d]); 
    A=[0]*N
    wd=w[0,d]; c0=wd.coeff(x,0); c1=wd.coeff(x,1)
    for i in range(N): A[i]=c0*sd[i]+(c1*sd[i-1] if i else 0)
    r=[a+b for a,b in zip(r,A)]
assert r==F; print("F=w.V(x^2) verified")

print("det M(x)=",sp.factor(M.det()))
Msub=lambda k: M.subs(x,x**k)
# W_j=V(x^{2^j}); W_j = M(x^{2^j}) W_{j+1}
# F_j = F(x^{2^j}) = w(x^{2^j}) W_{j+1};  express W_{j+1} via W_1:  W_{j+1}=Minv(x^{2^j})...Minv(x^2) W_1
rows=[]
T=eye(4)
for j in range(0,6):
    wj=w.subs(x,x**(2**j))
    rows.append(sp.simplify(wj*T))
    T=(Msub(2**(j+1))).inv()*T
for j in range(2,7):
    A=Matrix.vstack(*rows[:j])
    ns=A.T.nullspace()
    print("order",j-1,"nullspace dim",len(ns))
    if ns:
        v=ns[0]; den=sp.lcm([sp.fraction(sp.together(e))[1] for e in v]); v=(v*den).applyfunc(sp.cancel)
        g=sp.gcd_list([sp.Poly(e,x) for e in v]) if False else None
        print([sp.factor(e) for e in v]); 
        print("degrees",[sp.degree(e,x) for e in v])
        break

# verify relation on power series
import itertools
P=[sp.Poly(sp.cancel(e),x) for e in v]
Nn=512
def Fk(k):  # F(x^k) coefficients to Nn
    r=[0]*Nn
    for i in range(Nn):
        if i*k<Nn: r[i*k]=u[i]
    return r
def mulp(poly,ser):
    cs=poly.all_coeffs()[::-1]; r=[0]*Nn
    for d,c in enumerate(cs):
        if c==0: continue
        for i in range(Nn-d): r[i+d]+=int(c)*ser[i]
    return r
tot=[0]*Nn
for j in range(5):
    t=mulp(P[j],Fk(2**j)); tot=[a+b for a,b in zip(tot,t)]
print("relation residual nonzero count (deg<512):",sum(1 for a in tot if a))
open('relation.txt','w').write(repr([str(sp.expand(e)) for e in v]))
