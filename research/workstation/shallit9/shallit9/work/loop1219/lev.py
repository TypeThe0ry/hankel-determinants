import sys; sys.path.insert(0,'.')
from h import *
from flint import fmpz_poly
a=seq(1<<13)
def v2(x):
    x=abs(int(x)); c=0
    while x%2==0: x//=2; c+=1
    return c
for j in range(3,11):
    p=2**j; U=fmpz_poly(a[p:2*p])
    w=[v2(U(1))]
    for i in range(1,j+1):
        Phi=fmpz_poly([1]+[0]*(2**(i-1)-1)+[1])
        w.append(v2(U.resultant(Phi)))
    vj=(p+{1:-2,2:10,0:6}[j%3])//14
    nu=[w[i]-2**(i-1)*(j-i-3) for i in range(1,j-2)]
    print(j,p,'v_j',vj,'w_i (i=0..j):',w,'sum',sum(w),'nu_i (i=1..j-3):',nu)
