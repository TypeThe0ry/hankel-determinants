# Theorem main for base b: det H^(k)_n == 0  <=>  HH(n,n+k), for 0<=k<=K, 1<=n<=N, (n,k)!=(1,0).
# Determinants modulo two primes (a nonzero residue proves det != 0; "zero" means zero mod both).
import sys, flint
b=int(sys.argv[1]); K=int(sys.argv[2]); N=int(sys.argv[3]); c=b-1
PR=[2**61-1, 2**31-1]
def sb(z):
    r=0
    while z: r+=z%b; z//=b
    return r
def HH(x,y):
    l=1
    while b**(l-1)<=max(x,y):
        L=b**(l-1); P=b*L
        if L+2<=x%P<=c*L-1 and L+2<=y%P<=c*L-1: return True
        l+=1
    return False
bad=0; cnt=0
S=[sb(z) for z in range(K+2*N+2)]
for k in range(K+1):
  for p in PR:
    pass
  for n in range(1,N+1):
    if (n,k)==(1,0): continue
    z=True
    for p in PR:
      M=flint.nmod_mat(n,n,[S[i+j+k]%p for i in range(n) for j in range(n)],p)
      if M.det()!=0: z=False; break
    cnt+=1
    if z!=HH(n,n+k):
      bad+=1; print('DISAGREE',b,k,n,z)
print('b=%d K=%d N=%d pairs=%d disagreements=%d'%(b,K,N,cnt,bad))
