# Checks for Section 4 of the note (shifted Hankel matrices of the base-b sum of digits). Exact integer arithmetic.
#  (A) Small-shift rule (the interval formula of Remark 4.3): for consecutive d<e in D, corank H^(k)_n = max(0, min(n-d-2, e-k-n)),
#      where H^(k)_n=[s_b(i+j+k)]_{i,j<n}.  All orders where this fails are listed.
#  (B) Theorem 1.3 and Proposition 3.1: W1_n=[1+nu_b(i+j+2)]: the recursion at every residue (up to sign), the set of
#      nonsingular orders, and sigma1_n > 0 on it.
#  (C) Proposition 4.6: theta1_{bq} = theta1_q + (b-1) - (b/2) sigma_q whenever S1_q != 0 and D_q != 0
#      (theta1_n = det H^(1)_n / 1^T adj(H^(1)_n) 1).
#  (D) Corner determinants: for d in D, det H^(1)_{d+2}, det H^(2)_{d+2} and det[s_b(i+j-1)]_{d+3} (with s_b(-1)=0)
#      are nonzero; the values rho_d = r^T (H^(1)_{d+2})^{-1} r, r=(s_b(0),...,s_b(d+1)), are printed.
import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
def run(b,NM,KM):
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def nu(m):
        c=0
        while m%b==0: m//=b;c+=1
        return c
    def inD(n):
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    def dS(n,f):
        if n==0: return (1,0)
        M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
        return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
    Dl=[n for n in range(b*b*(NM+KM)+3) if inD(n)]
    fails={}
    for k in range(1,KM+1):
        for n in range(1,NM+1):
            d=max(m for m in Dl if m+2<=n) if n>=2 else None
            if d is None: pred=0
            else:
                e=min(m for m in Dl if m>d); pred=max(0,min(n-d-2,e-k-n))
            M=fmpz_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]); cor=n-M.rank()
            if cor!=pred: fails.setdefault(k,[]).append(n)
    print('b=%d (A) k<=%d, n<=%d: shifts k with failures of the rule, and the orders:'%(b,KM,NM),fails)
    q0=NM//b
    W=[dS(n,lambda m:1+nu(m+1)) for n in range(q0+2)]; W1=[dS(n,lambda m:1+nu(m+2)) for n in range(NM+1)]
    def Gq(q):
        if q==0: return 1
        return int(fmpz_mat(q+1,q+1,[(1+nu(i+j+1) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
    badB=[]
    for q in range(q0+1):
        g=Gq(q)
        for rho in range(b):
            n=b*q+rho
            if n==0 or n>NM: continue
            D1,S1=W1[q]; const=W1[n][0]-W1[n][1]; lin=W1[n][1]      # det(N1_n+cU)=const+c*lin
            if rho in (0,b-1):
                Dp,Sp=W[q] if rho==0 else W[q+1]
                pc=Dp**(b-1)*D1; pl=Dp**(b-2)*((b-1)*Sp*D1+Dp*S1)
            elif rho in (1,b-2):
                Dp=W[q][0] if rho==1 else W[q+1][0]
                pc=0; pl=(Dp**(b-3) if b>3 else 1)*D1*g*g
            else: pc=pl=0
            if not ((const,lin)==(pc,pl) or (const,lin)==(-pc,-pl)): badB.append(n)
    badB2=[n for n in range(1,NM+1) if (inD(n) or inD(n+1) or inD(n-1)) and (W1[n][0]==0 or Fr(W1[n][1],W1[n][0])<=0)]
    print('      (B) n<=%d: recursion failures:'%NM,badB,' D1=0 or sigma1<=0 on E=D u (D-1) u (D+1), n>=1:',badB2)
    print('          orders outside D with D1 != 0:',[n for n in range(NM+1) if W1[n][0]!=0 and not inD(n)][:16],'...')
    print('          nonsingular orders 1<=n<=NM equal E:',all((W1[n][0]!=0)==(inD(n) or inD(n+1) or inD(n-1)) for n in range(1,NM+1)))
    H1=[dS(n,lambda m:s(m+1)) for n in range(NM+1)]
    badC=[];cnt=0
    for q in range(1,q0+1):
        if H1[q][1]==0 or W[q][0]==0: continue
        if H1[b*q][1]==0: badC.append(q); continue
        cnt+=1
        if Fr(H1[b*q][0],H1[b*q][1]) != Fr(H1[q][0],H1[q][1])+(b-1)-Fr(b,2)*Fr(W[q][1],W[q][0]): badC.append(q)
    print('      (C) checked %d values of q, failures:'%cnt,badC)
    badD=[];vals=[]
    for d in Dl:
        n=d+3
        if n>NM: break
        A=H1[n-1][0]
        H2=int(fmpz_mat(n-1,n-1,[s(i+j+2) for i in range(n-1) for j in range(n-1)]).det())
        Bm=int(fmpz_mat(n,n,[s(i+j-1) for i in range(n) for j in range(n)]).det())
        if A==0 or H2==0 or Bm==0: badD.append(d)
        else: vals.append((d,str(Fr(-Bm,A))))
    print('      (D) d with a vanishing corner determinant:',badD,' rho_d:',vals)
if __name__=='__main__':
    for b,NM,KM in ((3,90,12),(4,100,12),(5,130,6),(6,120,7),(7,110,8)): run(b,NM,KM)
