import sys
N=int(sys.argv[1])
phi=lambda x:(x*x+1)/(x*x+4*x-2)
u=lambda x:-(2*x+1)/((x-2)*(x*x+2*x+2)); v=lambda x:x/(2*x+1)
X=[None,1.0,-1/3,phi(1.0)]
for q in range(4,N//4+3):
    m,r=divmod(q,4); X.append([X[m]/4,phi(X[m]),-1/3,phi(X[m+1])][r])
T=[None,0.0,0.5,1/3]
for n in range(4,N+1):
    q,r=divmod(n,4); n0=-(-n//4)
    T.append(T[n0]+[u(X[q]),u(X[q]),v(X[q]),v(X[q+1])][r])
def b4(n):
    s=''
    while n: s=str(n%4)+s; n//=4
    return s
s=sorted(range(2,N+1),key=lambda n:abs(T[n]))[:25]
for n in s: print(n,b4(n),T[n])
print('neg count',sum(1 for n in range(2,N+1) if T[n]<0))
