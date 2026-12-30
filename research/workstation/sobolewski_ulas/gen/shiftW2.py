import sys
from flint import fmpz_mat
b,NM=int(sys.argv[1]),int(sys.argv[2])
def nu(m):
    k=0
    while m%b==0: m//=b;k+=1
    return k
def dS(n,sh):
    if n==0: return (1,0)
    M=fmpz_mat(n,n,[1+nu(i+j+sh) for i in range(n) for j in range(n)]); D=int(M.det())
    return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
def G(q):
    if q==0: return 1
    return int(fmpz_mat(q+1,q+1,[(1+nu(i+j+1) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
W=[dS(n,1) for n in range(NM+3)]; W1=[dS(n,2) for n in range(b*NM+b)]; Gs=[G(q) for q in range(NM+1)]
bad=[]
for q in range(NM):
    for rho in range(b):
        n=b*q+rho
        if n==0: continue
        D1,S1=W1[q]; const=W1[n][0]-W1[n][1]; lin=W1[n][1]   # det(N1+cU)=const+c*lin
        if rho in (0,b-1):
            Dp,Sp=W[q] if rho==0 else W[q+1]
            pc=Dp**(b-1)*D1; pl=Dp**(b-2)*((b-1)*Sp*D1+Dp*S1)
        elif rho in (1,b-2):
            Dp=W[q][0] if rho==1 else W[q+1][0]
            if b==3: Dp=1
            pc=0; pl=Dp**(b-3)*D1*Gs[q]**2
        else: pc=pl=0
        if not ((const,lin)==(pc,pl) or (const,lin)==(-pc,-pl)): bad.append(n)
print(b,'failures:',bad)
