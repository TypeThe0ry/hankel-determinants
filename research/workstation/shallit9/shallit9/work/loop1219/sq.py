from h import *
from flint import fmpz_poly, fmpz
r={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}
def sig(c,j):
    w=[c]
    for _ in range(j): w=[y for x in w for y in r[x]]
    return w
def v2(x):
    x=abs(int(x)); v=0
    while x and x%2==0: x//=2; v+=1
    return v
a=seq(70000)
# verify circulant formula on (16,16)
for j in range(1,9):
    for c in (1,2,3,4):
        U=fmpz_poly(sig(c,j))
        out=[]
        for m in range(1,j+1):
            phi=fmpz_poly([1]+[0]*(2**(m-1)-1)+[1])
            N=U.resultant(phi)
            out.append((v2(N), int(abs(N))>>v2(N) if abs(N)<10**14 else '..'))
        print(j,c,out)
