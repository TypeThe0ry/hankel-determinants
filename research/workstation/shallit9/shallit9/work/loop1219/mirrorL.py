import sys; sys.path.insert(0,'.')
from h import *
a=seq(1<<12)
for j in range(2,8):
    p=2**j; u=a[p:2*p]
    C=fmpz_mat(p,p,[u[(i+k)%p] for i in range(p) for k in range(p)]); Sn=C.snf()
    inv=sorted(abs(int(Sn[i,i])) for i in range(p))
    def d(m):
        r=1
        for x in inv[:m]: r*=x
        return r
    eps=a[p-1]-a[2*p-1]
    ok=True; cnt=0
    for i in range(1,(p-1)//2+1):
        if p-2*i-1<0: break
        A=int(hank(a,p+1+i,p-2*i-1).det()); B=int(hank(a,p-i,p+2*i+1).det()); m=d(p-i+1); t=eps**(2*i+1)*B
        if not ((A-t)%m==0 or (A+t)%m==0): ok=False
        cnt+=1
    print(j,p,'eps',eps,'left mirror congruence holds for',cnt,'values of i:',ok)
