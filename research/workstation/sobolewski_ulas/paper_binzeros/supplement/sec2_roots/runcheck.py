from fractions import Fraction as F
import flint
def S(v,t):
    s=0;j=0
    while v:
        if v&1: s+=t**j
        v>>=1;j+=1
    return s
def det(M):
    n=len(M); M=[r[:] for r in M]; d=F(1)
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]!=0),None)
        if p is None: return F(0)
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d*=M[c][c]
        for r in range(c+1,n):
            f=M[r][c]/M[c][c]
            if f: M[r]=[a-f*b for a,b in zip(M[r],M[c])]
    return d
def U(n,t):
    m=n-1; b=bin(m)[2:][::-1]; K=len(b)-1; tot=F(0)
    for i in range(K+1):
        lam=1; j=i
        while j+1<=K and b[j+1]==b[i]: j+=1; lam+=1
        tot+= t**i*F(2)**(lam-1)/(t**lam-F(2)**lam)
    return tot
bad=0;cnt=0
for t in [F(3,5),F(-7,3),F(5),F(-1,2),F(11,7)]:
    for n in range(2,41):
        H=det([[F(S(i+j,t)) for j in range(n)] for i in range(n)])
        G=det([[F(S(i+j+1,t)-S(i+j,t)) for j in range(n-1)]+[F(1)] for i in range(n)])
        cnt+=1
        if H!=(-1)**n*G*U(n,t): bad+=1; print('bad',t,n)
print('run formula checked',cnt,'bad',bad)
