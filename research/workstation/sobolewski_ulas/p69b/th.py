import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
from blk import cnt
blk=sys.argv[1]; N=int(sys.argv[2])
seq=[cnt(m,blk,2) for m in range(2*N+2)]
neg=[];zs=[];sz=[]
for n in range(1,N+1):
    M=fmpz_mat(n,n,[seq[i+j] for i in range(n) for j in range(n)]); D=int(M.det()); S=int((M+fmpz_mat(n,n,[1]*n*n)).det())-D
    P=[i%2 for i in range(n)]; Spp=int((M+fmpz_mat(n,n,[P[i]*P[j] for i in range(n) for j in range(n)])).det())-D
    if S==0: sz.append(n)
    elif Fr(D,S)<0: neg.append(n)
    if D==0: zs.append(n)
print(blk,'zeros',zs,'S=0',sz[:20],'theta<0',neg[:30])
