# Conjecture 4.1 of the note: for b>=3, n>=1, k>=0, (n,k)!=(1,0),
#   det[s_b(i+j+k)]_{i,j<n} = 0  iff  there is l>=1 such that n mod b^l and (n+k) mod b^l
#   both lie in [b^(l-1)+2, b^l-b^(l-1)-1].
# (1) exact comparison with the determinants; (2) for k=0,1 the rule agrees with the proved theorems,
# and for k=2,3,4 with the window rule "some e in D with e-k<=n<=e+2" (n>=2), for all n<10^5.
from flint import fmpz_mat
def pred(b,n,k):
    l=1
    while b**(l-1)+2<=n+k:
        P=b**l; lo,hi=b**(l-1)+2,P-b**(l-1)-1
        if lo<=n%P<=hi and lo<=(n+k)%P<=hi: return True
        l+=1
    return False
def run(b,NM,KM):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    S=[s(m) for m in range(2*NM+KM+5)]
    bad=[]
    for n in range(1,NM+1):
        for k in range(0,KM+1):
            z=fmpz_mat(n,n,[S[i+j+k] for i in range(n) for j in range(n)]).det()==0
            if z!=pred(b,n,k) and (n,k)!=(1,0): bad.append((n,k))
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    D=[inD(n) for n in range(100010)]
    bad2=[(n,k) for k in range(0,5) for n in range(2,100000) if pred(b,n,k)==any(D[e] for e in range(max(n-2,0),n+k+1))]
    print('b=%d: determinants n<=%d, k<=%d: mismatches %s; window rule k<=4, n<10^5: mismatches %s'%(b,NM,KM,bad,bad2[:5]))
if __name__=='__main__':
    for b in (3,4,5,6,7,8): run(b,60,60)
