import sys
from flint import fmpz_mat
b=int(sys.argv[1]); K=int(sys.argv[2]); N=int(sys.argv[3])
def s(x):
    t=0
    while x: t+=x%b; x//=b
    return t
def nu(x):
    k=0
    while x%b==0: x//=b; k+=1
    return k
bad=[];cnt=0
for k in range(0,K+1):
    for n in range(1,N):
        A=fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)])
        B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
        h=A.det(); T=-B.det()
        if T!=0:
            cnt+=1
            if h*T<=0: bad.append((k,n))
print('b',b,'theta>0 when T!=0: checked',cnt,'bad',bad[:30],len(bad))
badw=[];cw=0
for t in range(0,K+1):
    for n in range(1,N):
        A=fmpz_mat(n,n,[1+nu(i+j+t+1) for i in range(n) for j in range(n)])
        B=fmpz_mat(n+1,n+1,[(A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
        d=A.det(); S=-B.det()
        if d!=0:
            cw+=1
            sg=S*d  # sigma=S/d
            if not (0<=S*d and S*S<=d*d): badw.append((t,n))
        elif S!=0: badw.append(('S!=0',t,n))
print('sigma in [0,1] and D=0=>S=0: checked',cw,'bad',badw[:20],len(badw))
