import flint, sys
from collections import Counter
def nu3(z):
    v=0
    while z%3==0: z//=3; v+=1
    return v
def s3(z):
    r=0
    while z: r+=z%3; z//=3
    return r
w=lambda z:1+nu3(z); c=2
def det(n,f): return 1 if n==0 else int(flint.fmpz_mat(n,n,[f(i,j) for i in range(n) for j in range(n)]).det())
def adj1(n,f):
    if n==0: return 0
    return -int(flint.fmpz_mat(n+1,n+1,[(f(i,j) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)]).det())
def bord(n,f): return int(flint.fmpz_mat(n+1,n+1,[(f(i,j) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det())
def IH(k,n): return any(3**(l-1)+2<=n%3**l<=2*3**(l-1)-1 and 3**(l-1)+2<=(n+k)%3**l<=2*3**(l-1)-1 for l in range(1,14))
TM,NM=int(sys.argv[1]),int(sys.argv[2]); C=Counter(); ex={}
for m in range(1,TM):
  Wm=lambda i,j:w(i+j+m); Wp=lambda i,j:w(i+j+m+1); H=lambda i,j:s3(i+j+m)
  for q in range(1,NM):
    G=bord(q,Wm); Dp=det(q,Wp)
    if G!=0 and Dp!=0: continue
    d,e=det(q,Wm),det(q+1,Wm); h0,h1=det(q,H),det(q+1,H); T0,T1=adj1(q,H),adj1(q+1,H)
    ga=bord(q,H); P=d*h1+c*e*h0
    j=m-1; pred=(IH(3*j+1,3*q+1),IH(3*j+1,3*q+2),IH(3*j+2,3*q+1))
    key=(int(d!=0),int(e!=0),int(h0!=0),int(h1!=0),int(T0!=0),int(T1!=0),int(G!=0),int(Dp!=0),int(ga!=0),int(P!=0),pred)
    C[key]+=1; ex.setdefault(key,(m,q))
print('d e h0 h1 T0 T1 G Dp gam P | pred(3j+1,3q+1),(3j+1,3q+2),(3j+2,3q+1)')
for k,v in sorted(C.items()): print(k,v,ex[k])
