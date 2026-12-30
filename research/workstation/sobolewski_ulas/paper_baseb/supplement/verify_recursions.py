# Exact verification (absolute values) of every recursion used in the base-b proof.
import sys
from fractions import Fraction as Fr
from flint import fmpz_mat
def sd(n,b):
    s=0
    while n: s+=n%b; n//=b
    return s
def nu(m,b):
    v=0
    while m%b==0: m//=b; v+=1
    return v
def det(rows):
    n=len(rows)
    return 1 if n==0 else int(fmpz_mat(n,n,[x for r in rows for x in r]).det())
def run(b,NM):
    w=lambda m:1+nu(m,b)
    H=lambda n:det([[sd(i+j,b) for j in range(n)] for i in range(n)])
    S=lambda n:-det([[sd(i+j,b) for j in range(n)]+[1] for i in range(n)]+[[1]*n+[0]])   # 1^T adj(H_n) 1
    Dc=lambda n,c:det([[nu(i+j+1,b)+c for j in range(n)] for i in range(n)])
    G=lambda n:det([[w(i+j+1) for j in range(n)]+[1] for i in range(n+1)])
    hH={n:H(n) for n in range(0,NM+2)}; hS={n:S(n) for n in range(0,NM+2)}
    hD={n:Dc(n,1) for n in range(0,NM+2)}; hD0={n:Dc(n,0) for n in range(0,NM+2)}; hG={n:G(n) for n in range(0,NM+2)}
    hSW={n:hD[n]-hD0[n] for n in hD}     # 1^T adj(W_n) 1
    bad=0; beta=b-1
    def chk(name,n,lhs,rhs):
        nonlocal bad
        if abs(lhs)!=abs(rhs): bad+=1; print('FAIL',name,b,n,lhs,rhs)
    for n in range(1,NM+1):
        q,r=divmod(n,b); n0=q+(1 if r else 0)
        # W-system
        for c in (1,2,5):
            Dq=lambda cc: hD0[q]+cc*hSW[q]
            if r==0: chk('D0',n,Dc(n,c),hD[q]**(b-1)*Dq(1+b*c))
            elif r==1 and b>=3: chk('D1',n,Dc(n,c),c*hD[q]**(b-2)*hG[q]**2)
            elif r==b-1: chk('Db-1',n,Dc(n,c),c*hD[q+1]**(b-2)*hG[q]**2)
            else: chk('Dz',n,Dc(n,c),0)
        if r==0: chk('G0',n,hG[n],hD[q]**(b-1)*hG[q])
        elif r==b-1: chk('Gb-1',n,hG[n],hD[q+1]**(b-1)*hG[q])
        else: chk('Gz',n,hG[n],0)
        # H-system
        if r==0:
            chk('H0',n,2*hH[n], beta**((b-1)*q)*hD[q]**(b-2)*(2*hD[q]*hH[q]+b*hSW[q]*hS[q]))
            chk('S0',n,hS[n], beta**((b-1)*q)*hD[q]**(b-1)*hS[q])
        elif r==1:
            if n>1:
                chk('H1',n,2*hH[n], beta**((b-1)*q)*hD[q]**(b-2)*(2*hD[q]*hH[q+1]+b*hSW[q]*hS[q+1]))
                chk('S1',n,hS[n], beta**((b-1)*q)*hD[q]**(b-1)*hS[q+1])
        elif r==2 and b>=4:
            chk('H2',n,hH[n], beta**((b-1)*q)*hD[q]**(b-3)*hG[q]**2*hS[q+1]); chk('S2',n,hS[n],0)
        elif r==b-1:
            e=(b-2)*(q+1)+q-1   # size of Z minus 1 ... power of beta in adj
            chk('Hb-1',n,hH[n], beta**(n-n0-1)*hD[q+1]**(b-3)*hG[q]**2*hS[q+1]); chk('Sb-1',n,hS[n],0)
        else:
            chk('Hz',n,hH[n],0); chk('Sz',n,hS[n],0)
        # eta, sigma closed forms and signs
        if hD[n]!=0 and n>=1:
            k=nu(n,b); 
            if Fr(hSW[n],hD[n])!=Fr((b-1)*b**k, b**(k+1)-1): bad+=1; print('FAIL sigma',b,n)
        if hS[n]!=0 and n>1:
            eta=Fr(hH[n],hS[n])
            if r in (0,1):   # signed recursion eta_n = eta_{n0} + (b/2) sigma_q
                if eta!=Fr(hH[n0],hS[n0])+Fr(b,2)*Fr(hSW[q],hD[q]): bad+=1; print('FAIL eta recursion',b,n)
            if eta<=0: bad+=1; print('FAIL eta sign',b,n,eta)
    print('base',b,'n<=',NM,'failures',bad)
for b,NM in ((3,100),(4,90),(5,80),(6,60),(7,60)): run(b,NM)
