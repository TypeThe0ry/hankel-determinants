# Theorem 1.4 (numerical check): for random weights modulo p = 2^61-1 the weighted base-b Hankel
# matrix [s_w(i+j)]_{i,j<n} is nonsingular exactly for n in the set N of Theorem 1.1, and its
# corank equals the distance to N.  Also checks the weighted recursion  S_w(n) = det Z * S_{w'}(n0)
# through the vanishing pattern of S_w(n) = 1^T adj(H_w(n)) 1  (nonzero iff n in D+1).
import sys, random, bisect
from flint import nmod_mat
p=(1<<61)-1
b=int(sys.argv[1]); NM=int(sys.argv[2]); random.seed(2026)
D=[0]
while len(D)<4096: D=sorted(set([d*b for d in D]+[d*b+b-1 for d in D]))
Dset=set(D)
N=sorted(set(x for d in D for x in (d,d+1,d+2) if x!=1))
bad=0
for trial in range(3):
    w=[random.randrange(1,p) for _ in range(40)]
    def s(m):
        r=0;j=0
        while m: r+=(m%b)*w[j]; m//=b; j+=1
        return r%p
    for n in range(1,NM+1):
        r=nmod_mat(n,n,[s(i+j) for i in range(n) for j in range(n)],p).rank()
        i=bisect.bisect_left(N,n); dist=min(abs(n-N[i]),abs(n-N[i-1]) if i>0 else 10**9)
        if n-r!=dist: bad+=1; print('corank mismatch',n,n-r,dist)
        rb=nmod_mat(n+1,n+1,[ (s(i+j) if (i<n and j<n) else (0 if (i==n and j==n) else 1)) for i in range(n+1) for j in range(n+1)],p).rank()
        if (rb==n+1)!=((n-1) in Dset): bad+=1; print('S pattern mismatch',n)
print('base',b,'n<=',NM,'3 random weight sequences, failures:',bad)
