import sys
from flint import fmpq_mat
from fractions import Fraction as Fr
for b,NM in ((3,84),(4,70),(5,130),(6,80),(7,60)):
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
    F=lambda x: Fr(int(x.p),int(x.q))
    pat={}; zeros=[]
    for n in range(1,NM+1):
        M=fmpq_mat(n,n,[s(i+j+2) for i in range(n) for j in range(n)])
        if M.det()==0: continue
        one=fmpq_mat(n,1,[1]*n); u=M.solve(one); e0=fmpq_mat(n,1,[1]+[0]*(n-1)); x=M.solve(e0)
        phi=sum(F(u[i,0]) for i in range(n)); psi=F(u[0,0]); chi=F(x[0,0])
        sg=lambda v:(v>0)-(v<0)
        if chi==0: zeros.append(n)
        # position: offsets to elements of D within [-2,2]
        offs=tuple(sorted((n-e, 'z' if e%b==0 else 'm') for e in range(max(0,n-2),n+3) if inD(e)))
        pat.setdefault(offs,set()).add((sg(phi),sg(psi),sg(chi), n%b))
    print('b=%d chi2 zeros at %s'%(b,zeros))
    for k in sorted(pat): print('   ',k,sorted(pat[k]))
