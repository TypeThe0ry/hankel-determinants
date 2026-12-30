import sys
from flint import fmpz_mat, nmod_mat
def sd(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
def rank(n,b,k=0,p=(1<<61)-1):
    return nmod_mat(n,n,[sd(i+j+k,b)%p for i in range(n) for j in range(n)],p).rank()
b=int(sys.argv[1]); NM=int(sys.argv[2])
nz=[]; defs=[]
for n in range(1,NM+1):
    r=rank(n,b)
    if r==n: nz.append(n)
    defs.append(n-r)
# print nonzero intervals
iv=[]; 
for n in nz:
    if iv and iv[-1][1]==n-1: iv[-1][1]=n
    else: iv.append([n,n])
print('base',b,'nonsingular intervals (mod p rank):',iv)
print('corank n=1..%d:'%NM, defs)
