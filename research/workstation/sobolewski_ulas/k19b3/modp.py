import flint,sys
def s3(n):
    t=0
    while n: t+=n%3; n//=3
    return t
N=int(sys.argv[1]); K=int(sys.argv[2]); primes=[2**61-1,5,7,11,13,17,19,23,29,31,37,41,43,47]
S=[s3(i) for i in range(2*N+K+2)]
Z={p:set() for p in primes}
for k in range(K):
    for p in primes:
        for n in range(1,N):
            M=flint.nmod_mat(n,n,[S[i+j+k] for i in range(n) for j in range(n)],p)
            if M.det()==0: Z[p].add((n,k))
ref=Z[primes[0]]
for p in primes[1:]:
    extra=Z[p]-ref
    print(p,len(extra),sorted(extra)[:8])
