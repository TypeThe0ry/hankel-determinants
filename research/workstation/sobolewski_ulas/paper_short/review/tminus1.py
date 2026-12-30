from flint import fmpz_mat
from fractions import Fraction as F
from common import *
import sys
NMAX=int(sys.argv[1])
gam=lambda r: 1/(F(-1,2)**r-1)
print("gamma1..4",[gam(r) for r in range(1,5)])
g=lambda L: sum((-1)**j*gam(L-j) for j in range(L))
print("g1..4",[g(L) for L in range(1,5)])
def S(N):
    r=runpos(N); return sum((-1)**k*gam(r[k]) for k in range(len(r)))
def S2(N):
    b=bits(N); tot=0; k=0
    while k<len(b):
        p=k
        while k+1<len(b) and b[k+1]==b[p]: k+=1
        L=k-p+1; tot+=(-1)**p*g(L); k+=1
    return tot
def s1(m):
    return sum((-1)**j for j,c in enumerate(bin(m)[2:][::-1]) if c=='1')
zs=[];bad=0
for n in range(2,NMAX+1):
    M=fmpz_mat(n,n,[s1(i+j) for i in range(n) for j in range(n)])
    z=(M.det()==0)
    assert S(n-1)==S2(n-1)
    if z!=(S(n-1)==0): bad+=1; print("disagree",n)
    if z: zs.append(n)
print("mismatch",bad)
print("zeros<=300",[x for x in zs if x<=300])
print("zeros",zs)
