# Rigorous: H_n(k) != 0 for ALL k >= 0, for every n in [N1,N2].
# Every factor of length L>=2 of a lies inside sigma^m(xy), xy a factor of length 2, 2^m >= L-1.
import sys, hashlib
from flint import nmod_mat, fmpz_mat
from multiprocessing import Pool
R={1:(1,2),2:(2,3),3:(1,4),4:(3,2)}
def sig(w): return [y for c in w for y in R[c]]
def F2():
    S={(1,2)}; ch=True
    while ch:
        ch=False
        for x,y in list(S):
            w=sig([x,y])
            for i in range(3):
                if (w[i],w[i+1]) not in S: S.add((w[i],w[i+1])); ch=True
    return sorted(S)
P1=2305843009213693951; P2=1000000007
def job(n):
    L=2*n-1; m=0
    while (1<<m)<L-1: m+=1
    facs=set()
    for xy in F2():
        w=list(xy)
        for _ in range(m): w=sig(w)
        b=bytes(w)
        for r in range(1<<m):
            facs.add(b[r:r+L])
    bad=0; hsh=hashlib.sha256()
    for f in sorted(facs):
        d=nmod_mat(n,n,[f[i+j] for i in range(n) for j in range(n)],P1).det()
        if d==0:
            d2=nmod_mat(n,n,[f[i+j] for i in range(n) for j in range(n)],P2).det()
            if d2==0 and fmpz_mat(n,n,[f[i+j] for i in range(n) for j in range(n)]).det()==0:
                bad+=1; print('ZERO',n,list(f),flush=True)
        hsh.update(str(int(d)).encode())
    return n,len(facs),bad,hsh.hexdigest()[:16]
if __name__=='__main__':
    N1,N2,pr=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
    print('F2',F2(),flush=True)
    with Pool(pr) as P:
        for n,c,bad,hx in P.imap(job,range(N1,N2+1)):
            print(n,c,bad,hx,flush=True)
