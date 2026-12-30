import sys; sys.path.insert(0,'.')
from h import *
a=seq(1<<12)
for j in range(2,8):
    p=2**j; u=a[p:2*p]
    C=fmpz_mat(p,p,[u[(i+k)%p] for i in range(p) for k in range(p)]); Sn=C.snf()
    inv=sorted(abs(int(Sn[i,i])) for i in range(p))
    # invariant factors sorted by divisibility: snf gives chain; sort ascending is consistent
    def d(m):
        r=1
        for x in inv[:m]: r*=x
        return r
    res=[]
    for i in range(0,p):
        A=int(hank(a,p+1+i,p).det()); B=int(hank(a,p-i,p).det()) if p-i>0 else 1
        m=d(p-i+1) if i>=1 else 0
        cong = (A-B)%m==0 or (A+B)%m==0 if m else abs(A)==abs(B)
        res.append((cong, B%m!=0 if m else None))
    print(j,p,'congruence holds for all i<p:',all(r[0] for r in res),'| # i with d_{p-i+1} not dividing H_{p-i} (=> H_{p+1+i} != 0 proved):',sum(1 for r in res[1:] if r[1]),'of',p-1)
