# Shift-2 valuation matrices W1_n=[1+nu_b(i+j+2)]: check
#   det(N1_{bq+rho}+cU) = +- D_p^{b-1} [ D1_q + c((b-1) sigma_p D1_q + S1_q) ],  rho=0: p=q;  rho=b-1: p=q+1
# (N1=W1-U, D1=det W1, S1=1^T adj(W1) 1, D_p=det W_p, sigma_p=1^T W_p^{-1} 1), and D1_n != 0, S1_n/D1_n >= 0 for n in D.
import sys
from flint import fmpz_mat, fmpq
from fractions import Fraction as Fr
b,NM=int(sys.argv[1]),int(sys.argv[2])
def nu(m):
    k=0
    while m%b==0: m//=b;k+=1
    return k
def dS(n,sh):
    if n==0: return (1,0)
    M=fmpz_mat(n,n,[1+nu(i+j+sh) for i in range(n) for j in range(n)]); D=int(M.det())
    return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
W=[dS(n,1) for n in range(NM+2)]; W1=[dS(n,2) for n in range(b*NM+b)]
bad=[]
for q in range(0,NM):
    for rho,p in ((0,q),(b-1,q+1)):
        n=b*q+rho
        if n==0: continue
        Dp,Sp=W[p]; D1,S1=W1[q]
        # det(N1_n+cU) = W1[n].D + (c-1) W1[n].S ; coefficients const and c:
        const=W1[n][0]-W1[n][1]; lin=W1[n][1]
        if Dp==0:
            if (const,lin)!=(0,0): bad.append((n,'Dp=0'))
            continue
        pc=Dp**(b-1)*D1; pl=Dp**(b-2)*((b-1)*Sp*D1+Dp*S1)
        if not ((const,lin)==(pc,pl) or (const,lin)==(-pc,-pl)): bad.append((n,const,lin,pc,pl))
print('recursion failures:',bad)
zs=[n for n in range(b*NM) if W1[n][0]==0]
print('D1_n=0 for n in D:',[n for n in zs if inD(n)],'; nonzero outside D:',[n for n in range(b*NM) if W1[n][0]!=0 and not inD(n)][:30])
print('sigma1 on D:',[(n,str(Fr(W1[n][1],W1[n][0]))) for n in range(b*NM) if inD(n)][:14])
