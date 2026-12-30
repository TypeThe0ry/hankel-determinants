from flint import fmpz_mat, fmpq
b=3;c=2
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def w(m):
    k=1
    while m%b==0: m//=b;k+=1
    return k
def inD(n):
    if n<0: return False
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
def Qh(n,sh=3):
    H=fmpz_mat(n,n,[s(i+j+sh) for i in range(n) for j in range(n)])
    if H.det()==0: return None
    X=H.solve(fmpz_mat(n,2,[1 if j==0 else (1 if i==0 else 0) for i in range(n) for j in range(2)]))
    return sum(X[i,0] for i in range(n)), X[0,0], X[0,1]
def Wd(q):
    W=fmpz_mat(q,q,[w(i+j+1) for i in range(q) for j in range(q)])
    Y=W.solve(fmpz_mat(q,1,[1 if i==0 else 0 for i in range(q)]))
    return sum(Y[i,0] for i in range(q))/c, Y[0,0]
for q in range(1,30):
    if not(inD(q) or inD(q-1)): continue
    k,beta=Wd(q)
    for n in range(max(1,3*q-3),3*q+2):
        r=Qh(n)
        if r is None or n<1: continue
        ph,ps,ch=r
        out=''
        if ph!=0:
            out='psi/(k phi)=%s  (chi-k psi)/beta=%s'%(ps/(k*ph), (ch-k*ps)/beta)
        print(q,n,'phi=%.4g psi=%.4g chi=%.4g'%(float(ph),float(ps),float(ch)),out)
