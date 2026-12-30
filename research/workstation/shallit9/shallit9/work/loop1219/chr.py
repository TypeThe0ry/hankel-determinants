import sys; sys.path.insert(0,'.')
from h import *
a=seq(9000)
def D(n,k):
    # hankel (n+1)x(n+1) with last row replaced by ones
    m=n+1
    L=[a[k+i+j] for i in range(m-1) for j in range(m)]+[1]*m
    return int(fmpz_mat(m,m,L).det())
bad=0;pos=0;tot=0;up=0
import collections
runs=collections.Counter()
for k in range(0,400,7):
    prev=None
    for n in range(1,60):
        H0,S0=map(int,HS(a,n,k)); H1,S1=map(int,HS(a,n+1,k))
        d=D(n,k)
        if S1*H0-S0*H1!=d*d: bad+=1
        tot+=1; pos+=(S0*S1>0)
print('identity violations',bad,'of',tot,'frac S_nS_{n+1}>0:',pos/tot)
# sign of S itself vs (-1)^{n(n-1)/2} etc
c=collections.Counter()
for k in range(0,300,5):
    for n in range(1,60):
        H,S=map(int,HS(a,n,k)); c[(n%4,(S>0)-(S<0),(H>0)-(H<0))]+=1
for key in sorted(c): print(key,c[key])
