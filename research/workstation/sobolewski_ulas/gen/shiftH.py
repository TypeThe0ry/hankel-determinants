import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
b,NM,k=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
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
def b_(n):
    r=''
    while n: r=str(n%b)+r; n//=b
    return r or '0'
Hk=[dS(n,lambda m:s(m+k)) for n in range(NM+1)]
H0=[dS(n,s) for n in range(NM+1)]
W=[dS(n,lambda m:1+nu(m+1)) for n in range(NM+1)]
W1=[dS(n,lambda m:1+nu(m+2)) for n in range(NM+1)]
fr=lambda t:(str(Fr(t[0],t[1])) if t[1] else ('inf' if t[0] else '0/0'))
print('n base | H^(k)!=0 S^(k)!=0 theta^(k) | eta=H/S | sigma | sigma1')
for n in range(1,NM+1):
    if Hk[n][0] or Hk[n][1]:
        print(n,b_(n),'|',int(Hk[n][0]!=0),int(Hk[n][1]!=0),fr(Hk[n]),'|',fr(H0[n]),'|',fr((W[n][1],W[n][0])),'|',fr((W1[n][1],W1[n][0])))
