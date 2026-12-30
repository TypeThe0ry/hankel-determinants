# Roots of H(n,t) other than 0, 2*zeta are roots of R_n(z)=sum_k 2^(k-1) z^k/(z^{r_k}-1), t=2z.
# Numerator: group by r. Q6.3: max |z|; Q6.2: squarefree test.
import sys
from flint import fmpq_poly, fmpz_poly
def rk(n):
    N=n-1; K=N.bit_length()-1; b=[(N>>i)&1 for i in range(K+1)]
    r=[0]*(K+1); c=0
    for k in range(K,-1,-1):
        c = c+1 if (k<K and b[k]==b[k+1]) else 1
        r[k]=c
    return r
z=fmpz_poly([0,1])
def numer(n):
    r=rk(n); byr={}
    for k,rr in enumerate(r):
        byr[rr]=byr.get(rr,fmpz_poly([0]))+ (2**k)*z**k
    rs=sorted(byr); P=fmpz_poly([0])
    for a in rs:
        t=byr[a]
        for b in rs:
            if b!=a: t=t*(z**b-1)
        P+=t
    return P,rs
if __name__=='__main__':
    import numpy as np
    NMAX=int(sys.argv[1]); best=(0,0,0); nsq=[]
    for n in range(2,NMAX+1):
        P,rs=numer(n)
        # remove cyclotomic part: gcd with prod(z^b-1)
        D=fmpz_poly([1])
        for b in rs: D=D*(z**b-1)
        g=P.gcd(D)
        while g.degree()>0:
            P=P//g; g=P.gcd(D)
        # strip z powers
        co=P.coeffs()
        while co and co[0]==0: co=co[1:]
        P=fmpz_poly(co)
        if P.degree()<1: continue
        g=P.gcd(P.derivative())
        if g.degree()>0: nsq.append((n,g.degree()))
        rt=np.roots([int(c) for c in reversed(P.coeffs())])
        m=max(abs(rt)); 
        if m>best[0]: best=(m,n,rt[np.argmax(abs(rt))])
    print('max |z|',best,'  (3+sqrt5)/4=',(3+5**.5)/4)
    print('non-squarefree:',nsq[:40],len(nsq))
