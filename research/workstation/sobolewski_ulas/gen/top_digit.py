import sys
from flint import fmpz_mat
def run(b,a,NM):
    def cnt(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    C=[cnt(m) for m in range(2*NM+5)]
    non=[]
    for n in range(1,NM+1):
        M=fmpz_mat(n,n,[C[i+j] for i in range(n) for j in range(n)])
        if M.det()!=0: non.append(n)
    # intervals
    iv=[];s=non[0];p=s
    for x in non[1:]:
        if x!=p+1: iv.append((s,p)); s=x
        p=x
    iv.append((s,p)); print('b=%d a=%d n<=%d nonsingular intervals:'%(b,a,NM),iv)
for b,a,NM in ((4,3,140),(5,4,140),(6,5,120),(7,6,110),(5,3,140),(6,4,120),(6,3,120),(6,2,120),(7,3,110)):
    run(b,a,NM); sys.stdout.flush()
