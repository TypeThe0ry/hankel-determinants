from flint import fmpz_mat
for b,NM in ((3,84),(4,90),(5,130),(6,80),(7,60),(8,70)):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    S=[s(m) for m in range(2*NM+10)]
    det=lambda k,n: int(fmpz_mat(n,n,[S[i+j+k] for i in range(n) for j in range(n)]).det()) if n else 1
    bad=[];cnt=0;zero=[]
    for n in range(1,NM+1):
        h2=det(2,n)
        if h2==0: continue
        h4=det(4,n-1); cnt+=1
        if h4==0: zero.append(n); continue
        pos=(h4>0)==(h2>0)
        if pos!=(n%b in (0,b-1) or n==1): bad.append(n)
    print('b=%d n<=%d: orders %d; chi2=0 at %s; rule (chi2>0 iff n=0,b-1 mod b or n=1) fails at %s'%(b,NM,cnt,zero,bad))
