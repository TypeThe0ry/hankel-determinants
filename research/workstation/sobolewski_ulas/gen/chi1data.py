import sys
from flint import fmpq_mat
from fractions import Fraction as Fr
b=int(sys.argv[1]); NM=int(sys.argv[2]); c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    t=1
    while m%b==0: m//=b; t+=1
    return t
def inD(n):
    if n<0: return False
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
F=lambda x: Fr(int(x.p),int(x.q))
def gram(n,f):
    if n==0: return (Fr(0),Fr(0),Fr(0))
    M=fmpq_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
    if M.det()==0: return None
    I=M.inv()
    return (sum(F(I[i,j]) for i in range(n) for j in range(n)), sum(F(I[0,j]) for j in range(n)), F(I[0,0]))
GW={n:gram(n,lambda i,j:w(i+j+1)) for n in range(NM+2)}
G1={n:gram(n,lambda i,j:s(i+j+1)) for n in range(1,NM+1)}
G0={n:gram(n,lambda i,j:s(i+j)) for n in range(1,NM+2)}
at={0:Fr(1)}
for q in range(1,NM):
    if inD(q):
        p,r=divmod(q,b); at[q]=at[p]-(GW[p][1] if r==0 else GW[p+1][1])
bad=[]
for n in range(2,NM+1):
    if G1[n] is None: continue
    A,B,X=G1[n]; q,r=divmod(n,b)
    typ='D' if inD(n) else 'D+1' if inD(n-1) else 'D-1' if inD(n+1) else 'D+2'
    if A!=0:
        th,mu,xi=1/A,B/A,X-B*B/A
        if r==0: ok=(mu,xi)==(GW[q][1]/c,0)
        else:
            p=q if r==1 else q+1
            ok=(mu,xi)==(at[q]-(b-2)*GW[p][1]/c, -GW[q][1]*GW[q+1][1]/(c*abs(GW[q+1][0]-GW[q][0]))-GW[p][2]/c)
        if not ok: bad.append(n)
        if len(sys.argv)>3: print(n,r,typ,'theta',th,'mu',mu,'xi',xi,'chi',X,'ratio mu^2/(theta*-xi)',float(mu*mu/(th*-xi)) if xi else None)
    else:
        if len(sys.argv)>3: print(n,r,typ,'T=0: psi',B,'chi',X, '| chi0_n',G0[n][2] if G0[n] else None,'chi0_{n+1}',G0[n+1][2] if G0[n+1] else None)
print('b',b,'formula failures at',bad)
