import sys
from flint import fmpz_mat, fmpz
b,a,Q=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def d(m): return c(m+1)-c(m)
def dt(q):
    if q==0: return (1,0)
    M=fmpz_mat(q,q,[d(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D, int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
def G(q):
    if q==0: return 1
    return int(fmpz_mat(q+1,q+1,[d(i+j) if j<q else 1 for i in range(q+1) for j in range(q+1)]).det())
DT=[dt(q) for q in range(b*Q+b+1)]; GG=[G(q) for q in range(Q+2)]
for q in range(1,Q+1):
    row=[q, DT[q], DT[q+1], GG[q]]
    for rho in range(1,b):
        row.append((rho,DT[b*q+rho]))
    print(*row)
