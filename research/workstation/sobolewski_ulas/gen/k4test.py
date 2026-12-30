# det H4_{n-1} = h0_{n+1} * leading 2x2 minor of (H0_{n+1})^{-1}
from flint import fmpq_mat
from fractions import Fraction as Fr
F=lambda x: Fr(int(x.p),int(x.q)); sg=lambda v:(v>0)-(v<0)
for b,NM in ((4,70),(5,130),(6,80),(3,84)):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    pat={}
    for N in range(2,NM+1):
        M=fmpq_mat(N,N,[s(i+j) for i in range(N) for j in range(N)])
        if M.det()==0: continue
        I=M.inv(); a,bb,c=F(I[0,0]),F(I[0,1]),F(I[1,1]); m2=a*c-bb*bb
        u=M.solve(fmpq_mat(N,1,[1]*N)); phi=sum(F(u[i,0]) for i in range(N)); p0=F(u[0,0]); p1=F(u[1,0])
        key=(N%b, tuple(e-N for e in range(N-3,N+3) if inD(e)))
        pat.setdefault(key,set()).add((sg(a),sg(bb),sg(c),sg(m2),sg(phi),sg(p0),sg(p1)))
    print('b=%d  key=(N mod b, offsets of D): signs (I00,I01,I11,minor2,phi,psi0,psi1)'%b)
    for k in sorted(pat): print('  ',k,sorted(pat[k]))
