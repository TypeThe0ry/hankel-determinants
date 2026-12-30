from flint import fmpz_mat, fmpq_mat
from fractions import Fraction as Fr
def c1(m):
    t=0
    while m: t+=(m%4==1); m//=4
    return t
NM=100
C=[c1(m) for m in range(2*NM+5)]
def val(x,p):
    if x==0: return 99
    v=0
    while x%p==0: x//=p; v+=1
    return v
rows=[]
for n in range(2,NM+1):
    M=fmpz_mat(n,n,[C[i+j] for i in range(n) for j in range(n)]); H=int(M.det())
    # S = 1^T adj 1 = det(M + J) - det(M)
    S=int(fmpz_mat(n,n,[C[i+j]+1 for i in range(n) for j in range(n)]).det())-H
    rows.append((n,H,S))
print('n: n mod 4 | v2(H) v3(H) H mod 3-part sign | v2(S) v3(S) | sign theta')
for n,H,S in rows:
    h3=H//(3**val(H,3)) if H else 0
    print(n,n%4,'| v2H',val(H,2),'v3H',val(H,3),'H/3^v mod 3',h3%3 if H else '-', '| v2S',val(S,2),'v3S',val(S,3),'| sg',(H>0)-(H<0),(S>0)-(S<0), '| H mod 5',H%5,'H mod 7',H%7)
