# independent re-check of A6 step 4 (written from scratch, not from day1 script)
import sys; sys.path.insert(0,'tools')
from seq import prefix, MORPHISM
F={s:MORPHISM[s][0] for s in MORPHISM}; G={s:MORPHISM[s][1] for s in MORPHISM}
c=[1,2,3,4]
def push(m,v):
    o=[0]*4
    for s in range(1,5): o[m[s]-1]+=v[s-1]
    return tuple(o)
def word(r):
    w=[2]
    for _ in range(r): w=[x for y in w for x in MORPHISM[y]]
    return w
ok=True
for r in range(0,7):
    N=[0]*4
    for x in word(r): N[x-1]+=1
    nu=tuple(a-b for a,b in zip(push(F,N),push(G,N)))
    S={nu}; seen=[S]; good=[]
    for L in range(0,60):
        good.append(any(sum(x*y for x,y in zip(c,v))!=0 for v in S))
        nS={push(F,v) for v in S}|{push(G,v) for v in S}
        if nS==S: break
        S=nS
    print("r=%d stabilised at L=%d, |S|=%d, all L have c.v!=0: %s"%(r,L,len(S),all(good)))
    ok&=all(good)
print("A6 step4 recheck:",ok)
# direct check: gcd(w(x),x^n-1)=1 over Q for n=2^j, j<=9, weights c, window h_m=a_{2^j+m}
from sympy import symbols, Poly, gcd
x=symbols('x')
a=prefix(2**11)
for j in range(0,10):
    n=2**j
    w=Poly(sum(a[n+m]*x**m for m in range(n)),x)
    g=gcd(w,Poly(x**n-1,x)); assert g.degree()==0,(j,g)
print("direct gcd(w,x^n-1)=1 for j<=9")
