import sys
from flint import nmod_mat
P=2305843009213693951
def run(b,NM):
    a=b-1
    def cnt(m):
        t=0
        while m: t+=(m%b==a); m//=b
        return t
    C=[cnt(m) for m in range(2*NM+5)]
    non=[]
    for n in range(1,NM+1):
        M=nmod_mat(n,n,[C[i+j] for i in range(n) for j in range(n)],P)
        if M.rank()==n: non.append(n)
    iv=[];s=non[0];p=s
    for x in non[1:]:
        if x!=p+1: iv.append((s,p)); s=x
        p=x
    iv.append((s,p)); print('b=%d top digit, n<=%d (rank mod p): nonsingular'%(b,NM),iv); sys.stdout.flush()
for b,NM in ((8,70),(9,90),(10,105),(6,230),(4,270),(5,260)):
    run(b,NM)
