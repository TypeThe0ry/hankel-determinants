# conjecture: for b>=3, n>=1, k>=0, (n,k)!=(1,0): det[s_b(i+j+k)]_{i,j<n}=0  iff  there is l>=1 with
# n mod b^l and (n+k) mod b^l both in G_l=[b^(l-1)+2, b^l-b^(l-1)-1].
import sys
from flint import fmpz_mat
b=int(sys.argv[1]); NM=int(sys.argv[2]); KM=int(sys.argv[3])
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
S=[s(m) for m in range(2*NM+KM+5)]
def pred(n,k):
    l=1
    while b**(l-1)+2<=n+k:
        P=b**l; lo,hi=b**(l-1)+2,P-b**(l-1)-1
        if lo<=n%P<=hi and lo<=(n+k)%P<=hi: return True
        l+=1
    return False
bad=[]
for n in range(1,NM+1):
    for k in range(0,KM+1):
        z=fmpz_mat(n,n,[S[i+j+k] for i in range(n) for j in range(n)]).det()==0
        if z!=pred(n,k) and (n,k)!=(1,0): bad.append((n,k,z))
print('b=%d n<=%d k<=%d: %d mismatches'%(b,NM,KM,len(bad)),bad[:12])
