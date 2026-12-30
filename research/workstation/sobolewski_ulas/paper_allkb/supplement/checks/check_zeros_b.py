# Theorem zeros (general b): D, G, T zero sets with exact determinants, 0<=t<T, 1<=n<N.  usage: python check_zeros_b.py b T N
import flint, sys
b=int(sys.argv[1]); c=b-1; T=int(sys.argv[2]); N=int(sys.argv[3])
def nu(z):
    v=0
    while z%b==0: z//=b; v+=1
    return v
w=lambda z:1+nu(z)
def sb(z):
    r=0
    while z: r+=z%b; z//=b
    return r
def both(a,a2,lo,hi):
    for l in range(1,10):
        L=b**(l-1); P=b*L
        if lo(L)<=a%P<=hi(L) and lo(L)<=a2%P<=hi(L): return True
    return False
from collections import Counter
C=Counter(); ex={}
for t in range(0,T):
  for n in range(1,N):
    D=flint.fmpz_mat(n,n,[w(i+j+t+1) for i in range(n) for j in range(n)]).det()
    G=flint.fmpz_mat(n+1,n+1,[(w(i+j+t+1) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det()
    Tm=flint.fmpz_mat(n+1,n+1,[(sb(i+j+t) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)]).det()
    r=((D==0)==both(n,n+t,lambda L:L+1,lambda L:c*L-1),(G==0)==both(n,n+t,lambda L:L,lambda L:c*L-1),(Tm==0)==both(n,n+t,lambda L:L+1,lambda L:c*L))
    C[r]+=1
    if not all(r) and r not in ex: ex[r]=(t,n,D==0,G==0,Tm==0)
print(b,C,ex)
