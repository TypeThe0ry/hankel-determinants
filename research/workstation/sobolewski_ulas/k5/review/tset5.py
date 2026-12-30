from fractions import Fraction as Fr
from flint import fmpq_mat, fmpz_mat
def F(x): return Fr(int(x.p), int(x.q))
def run(b,qlist):
    c=b-1
    def s(m):
        t=0
        while m: t+=m%b; m//=b
        return t
    def w(m):
        k=1
        while m%b==0: m//=b; k+=1
        return k
    def H1(n): return fmpz_mat(n,n,[s(i+j+1) for i in range(n) for j in range(n)])
    def W(n): return fmpz_mat(n,n,[w(i+j+1) for i in range(n) for j in range(n)])
    def hT(A,n):
        if n==0: return 1,0
        d=int(A.det()); B=fmpz_mat(n+1,n+1,[ (A[i,j] if i<n and j<n else (0 if i==n and j==n else 1)) for i in range(n+1) for j in range(n+1)])
        return d,-int(B.det())
    def bord(f,q):
        M=fmpz_mat(q+1,q+1,[f(i+j+1) if j<q else 1 for i in range(q+1) for j in range(q+1)]); return int(M.det())
    def alpha(q):
        X=fmpq_mat(W(q)).solve(fmpq_mat(q,1,[1]*q)); return F(X[0,0])
    def aq(q):
        M=fmpq_mat(q+1,q+1,[w(i+j+1) if j<q else 1 for i in range(q+1) for j in range(q+1)])
        X=M.transpose().solve(fmpq_mat(q+1,1,[0]*q+[1])); return F(X[0,0])
    for q in qlist:
        hq,Tq=hT(H1(q),q); hq1,Tq1=hT(H1(q+1),q+1)
        Dq,Sq=hT(W(q),q); Dq1,Sq1=hT(W(q+1),q+1)
        Gq=bord(w,q); gam=bord(s,q)
        g=Fr(Gq,Dq); dl=Fr(Dq1,Dq); sq=Fr(Sq,Dq); sq1=Fr(Sq1,Dq1); Dl=sq1-sq
        r=Fr(Dq*Tq1,c*Dq1*Tq); ups=Fr(gam,1)/(c*g*Tq)
        thq=Fr(hq,Tq); thq1=Fr(hq1,Tq1); al=alpha(q); al1=alpha(q+1); a=aq(q)
        assert r==-al1/al, 'r_q'
        assert Dl/(1+r)==-al/a
        for rho in (1,b-1):
            M=b*q+rho; hM,TM=hT(H1(M),M); thM=Fr(hM,TM)
            if rho==1: tau=(b-1)-Fr(b,2)*sq
            else: tau=c*(1-sq)+Fr(b-2,2)*sq1
            third=(thq-thq1)/(1+r)
            form=tau+thq1+third+c*(1+2*ups)*al/a
            # mu3: theta_M psibar_M
            X=fmpq_mat(H1(M)).solve(fmpq_mat(M,1,[1]*M)); psi=F(X[0,0])
            mu3=-al*(ups+Fr(b-2,c)) if rho==1 else -al*ups-Fr(b-2,c)*al1
            print(b,q,rho,'theta formula ok' if form==thM else 'THETA MISMATCH','mu3 ok' if thM*psi==mu3 else 'MU3 MISMATCH',
                  f'ups={float(ups):.4f} tau={float(tau):.4f} third={float(third):.4g} >=6/5:{tau>Fr(6,5) if rho!=1 else tau>0}')
run(5,[4,20,24]); run(6,[5,30,35]); run(7,[6,42]); run(10,[9]); run(12,[11])
