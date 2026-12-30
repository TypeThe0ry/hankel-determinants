# Checks for Section 5 of the note (shift k=1), exact integer/rational arithmetic.
# H1_n=[s_b(i+j+1)], h_n=det H1_n, T_n=1^T adj(H1_n) 1, W_q=[1+nu_b(i+j+1)], D_q, S_q,
# G_q=det[W_{(q+1)xq}|1], gamma_q=det[[s_b(i+j+1)]_{i<=q,j<q}|1], c=b-1.
# Z(p)=(-c)^{(b-2)p} sg(b-2)^p D_p^{b-2},  sg(m)=(-1)^floor(m/2),  Phi_q=D_q T_{q+1}+c D_{q+1} T_q.
import sys
from flint import fmpz_mat
from fractions import Fraction as Fr
def run(b,QM):
    c=b-1
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def w(m):
        k=1
        while m%b==0: m//=b;k+=1
        return k
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    def dS(n,f):
        if n<=0: return (1,0)
        M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
        return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
    def bord(q,f):
        if q==0: return 1
        return int(fmpz_mat(q+1,q+1,[(f(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
    H=lambda x:s(x+1); Wf=lambda x:w(x+1); sg=lambda m:(-1)**(m//2)
    NM=b*QM+b
    HT=[dS(n,H) for n in range(NM+2)]; W=[dS(n,Wf) for n in range(NM+2)]
    G=[bord(n,Wf) for n in range(NM+1)]; ga=[bord(n,H) for n in range(NM+1)]
    bad={}
    def chk(name,q,cond):
        if not cond: bad.setdefault(name,[]).append(q)
    for q in range(QM+1):
        h,T=HT[q]; h1,T1=HT[q+1]; D,S=W[q]; D1,S1=W[q+1]; g=G[q]; gm=ga[q]
        Phi=D*T1+c*D1*T
        Z0=(-c)**((b-2)*q)*sg(b-2)**q*D**(b-2); Z1=(-c)**((b-2)*(q+1))*sg(b-2)**(q+1)*D1**(b-2)
        # valuation determinants, signed
        chk('D_bq',q,W[b*q][0]==sg(b)**q*D**(b-1)*(D+b*S))
        chk('G_bq',q,G[b*q]==sg(b)**q*D**(b-1)*g)
        chk('D_bq+1',q,W[b*q+1][0]==(-1)**q*sg(b-2)**q*D**(b-2)*g*g)
        chk('D_bq+b-1',q,W[b*q+b-1][0]==(-1)**q*sg(b-2)**(q+1)*D1**(b-2)*g*g)
        chk('G_bq+b-1',q,G[b*q+b-1]==sg(b)**(q+1)*D1**(b-1)*g)
        # T, signed
        if q>=1: chk('T_bq',q,HT[b*q][1]==Z0*c**q*D*T)
        chk('T_bq+1',q,HT[b*q+1][1]==Z0*c**q*Phi)
        chk('T_bq+b-1',q,HT[b*q+b-1][1]==Z1*c**q*Phi)
        # h, signed (2*D*S in polynomial form)
        if q>=1: chk('h_bq',q,2*HT[b*q][0]==Z0*c**q*(2*D*(h+c*T)-b*S*T))
        # rho=1: 2 D^2 S
        X1=2*D*D*h1+D*(2*c*D-b*S)*T1+2*c*D1*D*h+c*D1*(2*c*D-b*S)*T-4*c*g*D*gm-2*c*c*g*g*T
        if D!=0: chk('h_bq+1',q,Fr(2*HT[b*q+1][0])==Fr(Z0*c**q*X1,D))
        # rho=b-1: 2 D1 * (D S) polynomial
        Y=2*D1*D*h1+(2*c*D*D1+(b-2)*S1*D-2*c*S*D1)*T1+2*c*D1*D1*h+c*T*(D1*(2*c*D1+(b-2)*S1)-2*c*S1*D1)-4*c*g*gm*D1
        if D1!=0: chk('h_bq+b-1',q,Fr(2*HT[b*q+b-1][0])==Fr(Z1*c**q*Y,D1))
        # P_q(t) of the note and Proposition 5.8
        def P(t): return D*h1+c*D1*h+((t+b-2)*D-c*S)*T1+c*((t+b-2)*D1-c*S1)*T-2*c*g*gm
        if D!=0: chk('P_rho1',q,Fr(HT[b*q+1][0])==Z0*c**q*P(1+Fr((b-2)*S,2*D)))
        if D1!=0: chk('P_rhob-1',q,Fr(HT[b*q+b-1][0])==Z1*c**q*P(1+Fr((b-2)*S1,2*D1)))
        if q>=1 and not inD(q): chk('Phi=0',q,Phi==0)
        if inD(q): chk('Phi!=0',q,Phi!=0)
        if b==3 and inD(q) and 3*q+2<=QM:
            Q=3*q+1; PQ=W[Q][0]*HT[Q+1][0]+2*W[Q+1][0]*HT[Q][0]-2*W[Q][1]*HT[Q+1][1]-4*W[Q+1][1]*HT[Q][1]
            chk('base3',q,Fr(PQ)==W[Q][0]*HT[Q+1][1]*(Fr(HT[Q+1][0],HT[Q+1][1])-Fr(HT[Q][0],HT[Q][1])) and Fr(HT[Q+1][0],HT[Q+1][1])-Fr(HT[Q][0],HT[Q][1])==(Fr(S1,D1)-(Fr(S,D) if q else 0))/2)
        # gamma, signed
        if q>=1: chk('gamma_bq',q,ga[b*q]==Z0*c**q*(D*gm+c*g*T))
        chk('gamma_bq+b-1',q,ga[b*q+b-1]==Z1*c**(q+1)*(D1*gm-g*T1))
        # Jacobi
        chk('jacobi',q,gm*gm==h*T1-h1*T and g*g==S1*D-D1*S)
        # middle residues
        if b>=4:
            N2=(b-2)*q+1
            if True:
                Dp=D**(b-4) if b>4 else 1
                chk('h_bq+2',q,HT[b*q+2][0]==-(-c)**(N2-1)*sg(b-4)**q*Dp*(-1)**q*g*g*c**q*Phi)
                Nb=(b-4)*(q+1)+2*q+1; Dp1=D1**(b-4) if b>4 else 1
                chk('h_bq+b-2',q,HT[b*q+b-2][0]==-(-c)**(Nb-1)*sg(b-4)**(q+1)*Dp1*(-1)**q*g*g*c**q*Phi)
            chk('T_mid',q,HT[b*q+2][1]==0 and HT[b*q+b-2][1]==0)
        for rho in range(3,b-2): chk('mid0',q,HT[b*q+rho]==(0,0))
        # sign rule and region on D
        if inD(q) and q>=1:
            chk('omega',q,Fr(g*gm*T,D)>=0)
            r=Fr(D*T1,c*D1*T)
            chk('region',q,(q%b==b-1 and Fr(-1,2)<=r<0) or (q%b==0 and r<=-2))
            # the formula for theta_n in the proof of Proposition 5.9 and the signs of its three terms
            dl=Fr(D1,D); Dl=Fr(S1,D1)-Fr(S,D); th=Fr(h,T); th1=Fr(h1,T1); om=Fr(g*gm*T,D); e=1 if dl>0 else -1
            chk('delta_sign',q,(dl>0)==(q%b==0))
            terms=(th-th1,-c*Dl,-2*om/(dl*T*T))
            chk('bracket_signs',q,all(-e*x>=0 for x in terms) and -e*terms[1]>0 and -e*(r+1)>0)
            for rho,tt in ((1,1+Fr((b-2)*S,2*D)),(b-1,1+Fr((b-2)*S1,2*D1))):
                tau=tt+b-2-c*Fr(S,D); n=b*q+rho
                thn=Fr(HT[n][0],HT[n][1])
                chk('theta_formula',q,thn==tau+th1+sum(terms)/(r+1) and tau>0 and thn>tau+th1)
            chk('gratio',q,Fr(G[b*q],W[b*q][0])==Fr(g,D+b*S) and Fr(G[b*q+b-1],W[b*q+b-1][0])==Fr(-D1,g))
    def reduced(n):
        # apply the three steps of Lemma 5.4 to the bordered matrix and compare every entry with the table
        M=[[H(i+j) for j in range(n)]+[1] for i in range(n)]+[[1]*n+[0]]
        for r in range(b-1,0,-1):
            for i in range(r,n,b):
                M[i]=[x-y for x,y in zip(M[i],M[i-1])]
        for j in range(n):
            if j%b:
                for i in range(n+1): M[i][j]-=M[i][j-j%b]
        for i in range(b-1,n,b):
            for r in range(1,b-1):
                M[i]=[x+y for x,y in zip(M[i],M[i-b+1+r])]
        for i in range(n):
            for j in range(n):
                r,rp,ww,ss=i%b,j%b,w(i//b+j//b+1),s(i//b+j//b)
                if r==0: e=ss+1 if rp==0 else (rp if rp<b-1 else c-c*ww)
                elif r<b-1: e=1 if rp==0 else (-c*ww if r+rp==b-1 else 0)
                else: e=c-c*ww if rp==0 else (0 if rp<b-1 else c*ww)
                if M[i][j]!=e: return False
            if M[i][n]!=(1 if i%b==0 else 0) or M[n][i]!=(1 if i%b==0 else 0): return False
        return M[n][n]==0
    for n in range(1,min(NM,6*b+2)): chk('reduced_matrix',n,reduced(n))
    E=lambda n: inD(n) or inD(n+1) or inD(n-1) or inD(n-2)
    for n in range(NM+1):
        chk('class_h',n,(HT[n][0]!=0)==E(n))
        if n>=1:
            chk('class_T',n,(HT[n][1]!=0)==(inD(n) or inD(n-1)))
            if inD(n) or inD(n-1): chk('theta>0',n,Fr(HT[n][0],HT[n][1])>0)
        # corank = distance to E
        if n<=min(NM,60):
            M=fmpz_mat(n,n,[H(i+j) for i in range(n) for j in range(n)])
            chk('corank',n,n-M.rank()==min(abs(n-m) for m in range(NM+60) if E(m)))
    print('b=%d q<=%d n<=%d:'%(b,QM,NM),bad or 'no failures')
if __name__=='__main__':
    for b,QM in ((3,30),(4,24),(5,25),(6,17),(7,14)): run(b,QM)
