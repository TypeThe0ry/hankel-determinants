# Base-b conjecture: det[s_b(i+j)]_{0<=i,j<n} != 0  iff  n>=2 and n in {d, d+1, d+2} for some d with all base-b digits in {0, b-1}.
# Stronger: corank(n) = distance from n to that set (n>=2).
import sys
from flint import nmod_mat
p=(1<<61)-1
def sd(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
b=int(sys.argv[1]); NM=int(sys.argv[2])
D=[0]
while len(D)<4096: D=D+[d*b+(b-1) for d in D] if False else sorted(set([d*b for d in D]+[d*b+b-1 for d in D]))
S=sorted(set(x for d in D for x in (d,d+1,d+2) if x>=2))
bad=[]
import bisect
S_arr=S
for n in range(2,NM+1):
    r=nmod_mat(n,n,[sd(i+j,b)%p for i in range(n) for j in range(n)],p).rank()
    i=bisect.bisect_left(S_arr,n)
    dist=min(abs(n-S_arr[i]) if i<len(S_arr) else 10**9, abs(n-S_arr[i-1]) if i>0 else 10**9)
    if n-r!=dist: bad.append((n,n-r,dist))
print('base',b,'n<=',NM,'mismatches (n,corank,dist):',bad[:10],len(bad))
