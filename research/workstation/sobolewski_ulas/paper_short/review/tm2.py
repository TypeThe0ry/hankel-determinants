from flint import fmpz_mat
import math
def s(m,t):
    return sum(t**j for j,c in enumerate(bin(m)[2:][::-1]) if c=='1')
NM=260
Z=[n for n in range(2,NM+1) if fmpz_mat(n,n,[s(i+j,-2) for i in range(n) for j in range(n)]).det()==0]
nk=[-(-2**(k+2)//3) for k in range(0,12)]
excl=set()
for x in nk: excl|={x-1,x,x+1}
pred=[n for n in range(2,NM+1) if n not in excl]
print("nk",nk); print("match",Z==pred); print(sorted(set(Z)^set(pred)))
print([bin(x)[2:] for x in nk[:8]])
for tt in (0,2):
    Z=[n for n in range(2,60) if fmpz_mat(n,n,[s(i+j,tt) if tt else (i+j)%2 for i in range(n) for j in range(n)]).det()==0]
    print(tt,Z[:5],len(Z))
