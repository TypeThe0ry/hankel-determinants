import flint
from collections import Counter
def nu3(z):
    v=0
    while z%3==0: z//=3; v+=1
    return v
def s3(z):
    r=0
    while z: r+=z%3; z//=3
    return r
w=lambda z:1+nu3(z)
def Dw(t,n): return 1 if n==0 else flint.fmpz_mat(n,n,[w(i+j+t+1) for i in range(n) for j in range(n)]).det()
def Gw(t,n): return flint.fmpz_mat(n+1,n+1,[(w(i+j+t+1) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det()
def Th(k,n):
    if n==0: return 0
    M=flint.fmpz_mat(n+1,n+1,[ (s3(i+j+k) if (i<n and j<n) else (0 if (i==n and j==n) else 1)) for i in range(n+1) for j in range(n+1)])
    return -M.det()
def gam(k,n): return flint.fmpz_mat(n+1,n+1,[(s3(i+j+k) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det()
C=Counter(); ex={}
for m in range(1,28):
  for q in range(0,60):
    d,e=Dw(m-1,q),Dw(m-1,q+1); T0,T1=Th(m,q),Th(m,q+1)
    Phi=d*T1+2*e*T0
    if Phi==0:
      key=tuple(int(v!=0) for v in (d,e,T0,T1,Gw(m-1,q),gam(m,q)))
      C[key]+=1; ex.setdefault(key,[]).append((m,q))
print(C)
for k,v in ex.items(): print(k,v[:8])
def v2(x):
    x=abs(int(x)); v=0
    while x%2==0: x//=2; v+=1
    return v
C2=Counter(); exs=[]
for m in range(1,28):
  for q in range(0,60):
    d,e=Dw(m-1,q),Dw(m-1,q+1); T0,T1=Th(m,q),Th(m,q+1)
    if 0 in (d,e,T0,T1): continue
    G=Gw(m-1,q); a,b=v2(d*T1),v2(2*e*T0)
    key=(G!=0, (a>b)-(a<b), d*T1+2*e*T0==0)
    C2[key]+=1
    if key[0] and key[1]==0 and len(exs)<10: exs.append((m,q,a,b))
print(C2, exs)
