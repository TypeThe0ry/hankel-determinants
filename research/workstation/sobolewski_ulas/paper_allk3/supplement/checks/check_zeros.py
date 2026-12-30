# Exact check of Theorem zeros: D, G (t<=T), T (k<=T) vanish exactly on the stated sets, n<N.
import flint, sys
def nu3(z):
    v=0
    while z%3==0: z//=3; v+=1
    return v
def s3(z):
    r=0
    while z: r+=z%3; z//=3
    return r
w=lambda z:1+nu3(z)
def M(n,m,f): return flint.fmpz_mat(n,m,[f(i,j) for i in range(n) for j in range(m)])
def both(a,b,lo,hi):
    for l in range(1,12):
        L=3**(l-1); P=3*L
        if lo(L)<=a%P<=hi(L) and lo(L)<=b%P<=hi(L): return True
    return False
T,N=int(sys.argv[1]),int(sys.argv[2]); bad=0; cnt=0
for t in range(0,T+1):
  for n in range(1,N):
    W=M(n,n,lambda i,j:w(i+j+t+1)); D=W.det()
    Gm=flint.fmpz_mat(n+1,n+1,[(w(i+j+t+1) if j<n else 1) for i in range(n+1) for j in range(n+1)]).det()
    H=flint.fmpz_mat(n+1,n+1,[(s3(i+j+t) if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)]).det()
    ok=(D==0)==both(n,n+t,lambda L:L+1,lambda L:2*L-1) and (Gm==0)==both(n,n+t,lambda L:L,lambda L:2*L-1) and (H==0)==both(n,n+t,lambda L:L+1,lambda L:2*L)
    cnt+=1; bad+=not ok
print('zeros: t,k<=%d n<%d cases %d bad %d'%(T,N,cnt,bad))
