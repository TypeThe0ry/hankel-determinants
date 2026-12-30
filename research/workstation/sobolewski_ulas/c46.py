# Conjecture 4.6 test: n=2^m+k, t=1. r=bitlength(k-1), L=m-r.
from fractions import Fraction as F
from closed import levels, H_closed
def parts(n):
    lv=levels(n); G=F(1); R=F(0)
    for k,r,typ,E,c in lv:
        u=F(1-2**r, 2**(r-1)); G*=c*u**E; R+=1/u
    return G,R,lv
for k in range(2,10):
    r=(k-1).bit_length(); E0=2**(r+1)-2*k+1
    out=[]
    for m in range(r+3,r+9):
        n=2**m+k; L=m-r
        G,R,lv=parts(n)
        assert (-1)**n*G*R==H_closed(n,F(1))
        ck=-R-sum(F(2**(j-1),2**j-1) for j in range(1,L+1))
        P=F(1)
        for j in range(1,L): P*=F(2**j-1)**(2**(m-j))
        q=G/P/F(2**L-1)**E0
        out.append((m,ck,q))
    cks={o[1] for o in out}
    print('k',k,'r',r,'E0',E0,'c_k',cks,'residual G/(prod (2^j-1)^{2^{m-j}} * (2^L-1)^E0):',[str(o[2]) for o in out])
