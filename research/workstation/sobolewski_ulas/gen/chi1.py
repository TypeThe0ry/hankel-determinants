from flint import fmpz_mat
for b,NM in ((3,84),(4,70),(5,130),(6,80),(7,60)):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    S=[s(m) for m in range(2*NM+8)]
    det=lambda n,k: int(fmpz_mat(n,n,[S[i+j+k] for i in range(n) for j in range(n)]).det()) if n else 1
    bad=[];cnt=0;zero=[]
    for n in range(1,NM+1):
        h1=det(n,1)
        if h1==0: continue
        h3=det(n-1,3); cnt+=1
        if h3==0: zero.append(n); continue
        pos=(h3>0)==(h1>0)
        if pos!=(n%b==0): bad.append(n)
    print('b=%d n<=%d: nonsingular H1 orders %d; chi1=0 at %s; sign rule (chi1>0 iff b|n) fails at %s'%(b,NM,cnt,zero,bad))
