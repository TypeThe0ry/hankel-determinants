# verify: H_n (block 11, binary) ~ [[H_{n0}, P],[P^T, Z]], Z=[d-2p], P=[p] (indices i'+j')
import flint
def c(m): return bin(m).count('11') if False else sum(1 for i in range(len(bin(m))-3) if bin(m)[2+i:4+i]=='11')
d=lambda m:c(m+1)-c(m); p=lambda m:m%2
bad=0
for n in range(2,60):
    n0=(n+1)//2; n1=n//2
    H=flint.fmpz_mat(n,n,[c(i+j) for i in range(n) for j in range(n)]).det()
    M=[[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i<n0 and j<n0: M[i][j]=c(i+j)
            elif i<n0: M[i][j]=p(i+j-n0)
            elif j<n0: M[i][j]=p(i-n0+j)
            else: M[i][j]=d(i+j-2*n0)-2*p(i+j-2*n0)
    bad+= flint.fmpz_mat(n,n,sum(M,[])).det()!=H
print('bad',bad)
