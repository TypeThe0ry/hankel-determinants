# check the kernel construction for the zero half of Conjecture 4.1
from flint import fmpq_mat, fmpz_mat
from fractions import Fraction as Fr
import sys
def run(b,NM,KM):
    c=b-1
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def w(m):
        k=1
        while m%b==0: m//=b; k+=1
        return k
    cnt=0
    for l in (1,2,3):
        B=b**(l-1); P=b**l
        lo,hi=B+2,P-B-1
        if lo>hi: continue
        for n in range(1,NM+1):
            r=n%P; Q=n//P
            if not lo<=r<=hi: continue
            for k in range(0,KM+1):
                rp=(n+k)%P
                if not lo<=rp<=hi: continue
                ys=[]
                for t in range(0,r-B):
                    L=(r-rp-t-B)%P
                    if not (r<=L<=P-B): continue
                    K=(L+t+k)//P
                    # zeta: kernel of Q x (Q+1) matrix [w(i'+j+K+1)]
                    if Q==0: z=[Fr(1)]
                    else:
                        M=fmpz_mat(Q,Q+1,[w(i+j+K+1) for i in range(Q) for j in range(Q+1)])
                        X,nul=M.nullspace(); assert nul>=1
                        z=[Fr(int(X[j,0])) for j in range(Q+1)]
                    y=[Fr(0)]*n
                    for j in range(Q+1): y[P*j+t]=-z[j]; y[P*j+t+B]=z[j]
                    Sz=sum(z)
                    assert all(sum(s(i+jj+k)*y[jj] for jj in range(n) if y[jj])==Sz for i in range(n)), (b,l,n,k,t)
                    ys.append((y,Sz))
                    if len(ys)==2: break
                assert len(ys)==2, ('two',b,l,n,k)
                (y1,s1),(y2,s2)=ys
                v=[s2*y1[i]-s1*y2[i] for i in range(n)] if s1!=0 else y1
                assert any(v) and all(sum(s(i+jj+k)*v[jj] for jj in range(n) if v[jj])==0 for i in range(n))
                cnt+=1
    print('b=%d: n<=%d, k<=%d: kernel vector constructed and verified in %d cases (l<=3)'%(b,NM,KM,cnt)); sys.stdout.flush()
run(5,80,40); run(6,90,40); run(4,80,40); run(7,70,30); run(3,100,40)
