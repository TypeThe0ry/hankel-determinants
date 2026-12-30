import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b,NM=int(sys.argv[1]),int(sys.argv[2])
def s(m):
    t=0
    while m: t+=m%b; m//=b
    return t
def nu(m):
    c=0
    while m%b==0: m//=b;c+=1
    return c
def dS(n,f):
    if n==0: return (1,0)
    M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
    return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
H1=[dS(n,lambda m:s(m+1)) for n in range(NM+2)]; H0=[dS(n,s) for n in range(NM+2)]
W=[dS(n,lambda m:1+nu(m+1)) for n in range(NM+2)]; W1=[dS(n,lambda m:1+nu(m+2)) for n in range(NM+2)]
def r(t): return Fr(t[0],t[1]) if t[1] else None
def b_(n):
    x=''
    while n: x=str(n%b)+x; n//=b
    return x or '0'
for n in range(2,NM+1):
    q,rho=divmod(n,b)
    if H1[n][0]==0: continue
    th=r(H1[n])
    info=[]
    for nm,arr in (('th1',H1),('eta',H0)):
        for sh in (0,1):
            v=r(arr[q+sh])
            if th is not None and v is not None: info.append('%s_q+%d: d=%s'%(nm,sh,th-v))
    print(n,b_(n),'rho',rho,'S1!=0' if H1[n][1] else 'S1=0','th=',th,'|',' ; '.join(info),'| sig_q',r((W[q][1],W[q][0])),'sig_q+1',r((W[q+1][1],W[q+1][0])),'sig1_q',r((W1[q][1],W1[q][0])))
