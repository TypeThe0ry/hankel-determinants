# Checks for the section on the shift by two (exact rational arithmetic).
# Gram data: for W_n: sigma=1^T W^-1 1, alpha=e_0^T W^-1 1, beta=e_0^T W^-1 e_0;
#            for H_n=[s_b(i+j)]: A=phi=1^T H^-1 1, B=psi=e_0^T H^-1 1, u=chi=e_0^T H^-1 e_0.
# Section 6 of the note: Lemma 6.1, Proposition 6.2, Lemmas 6.4, 6.6, Proposition 6.5, Theorem 6.3.
import sys
from flint import fmpq_mat
from fractions import Fraction as Fr
def run(b,NM):
    c=b-1; fails=[]
    def chk(name,cond,*info):
        if not cond: fails.append((name,)+info)
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def w(m):
        t=1
        while m%b==0: m//=b; t+=1
        return t
    def inD(n):
        if n<0: return False
        while n:
            if n%b not in (0,b-1): return False
            n//=b
        return True
    F=lambda x: Fr(int(x.p),int(x.q))
    def gram(n,f):
        if n==0: return (Fr(0),Fr(0),Fr(0))
        M=fmpq_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
        if M.det()==0: return None
        I=M.inv()
        return (sum(F(I[i,j]) for i in range(n) for j in range(n)), sum(F(I[0,j]) for j in range(n)), F(I[0,0]))
    def det(n,k):
        return fmpq_mat(n,n,[s(i+j+k) for i in range(n) for j in range(n)]).det() if n else 1
    GW={n:gram(n,lambda i,j:w(i+j+1)) for n in range(NM+2)}
    GH={n:gram(n,lambda i,j:s(i+j)) for n in range(1,NM+2)}
    # chi_n = det H^(2)_{n-1}/det H^(0)_n
    for n in range(2,min(NM,40)+1):
        if GH[n]: chk('u=h2/h0',GH[n][2]==F(det(n-1,2)/det(n,0)),n)
    a={}
    # --- W side
    for q in range(0,NM//b+1):
        if GW[q] is None: continue
        sg,al,be=GW[q]
        if b*q<=NM and q>=1:
            S2,A2,B2=GW[b*q]
            chk('W bq',(S2,A2,B2)==(b*sg/(1+b*sg),al/(1+b*sg),-al*al/(1+b*sg)),q)
        if inD(q):
            s1,a1,b1=GW[q+1]
            aq=(a1-al)/(s1-sg); a[q]=aq
            chk('a>0',aq>0,q); chk('a>=c alpha_q',aq>=c*al,q); chk('a>=alpha_{q+1}',aq>=a1,q)
            if b*q+1<=NM:
                S2,A2,B2=GW[b*q+1]
                chk('W bq+1',(S2,A2,B2)==(1,aq,aq*aq*(1+b*sg)-2*aq*al),q)
                if q>=1: chk('beta>=c a^2 (rho=1)',B2>=c*aq*aq,q)
            if b*q+b-1<=NM:
                S2,A2,B2=GW[b*q+b-1]
                chk('W bq+b-1',(S2,A2,B2)==(1,aq,aq*aq*(1+2*sg+(b-2)*s1)-2*aq*al),q)
                chk('beta>=c a^2 (rho=b-1)',B2>=c*aq*aq,q)
    for q in a:
        if b*q in a and q>=1: chk('a_{bq}',a[b*q]==(1+b*GW[q][0])*a[q]-GW[q][1],q)
        if b*q+b-1 in a: chk('a_{bq+b-1}',a[b*q+b-1]==(1+b*GW[q+1][0])*a[q]-GW[q+1][1],q)
    # --- H side
    cnt={}
    for n in range(2,NM+1):
        q,r=divmod(n,b)
        good = inD(n) or inD(n-1) or inD(n-2)
        chk('H nonsingular iff n in D,D+1,D+2',(GH[n] is not None)==good,n)
        if GH[n] is None: continue
        A,B,u=GH[n]
        chk('u<0',u<0,n)
        chk('A=0 iff n not in D+1',(A==0)==(not inD(n-1)),n)
        if A==0: chk('B<0',B<0,n)
        else: chk('A>0,B<=0',A>0 and B<=0,n)
        if r in (0,1) and GW[q] is not None:
            n0=q+r; sg,al,be=GW[q]; kap=Fr(b,2)*sg
            if n0==1:
                # limiting form: eta=0, m=1, d=0
                eta,m,d=Fr(0),Fr(1),Fr(0)
                eta,m,d=eta+kap,m-al,d-be/c
                chk('base n0=1',(A,B,u)==(1/eta,m/eta,d+m*m/eta),n); cnt['base']=cnt.get('base',0)+1
            elif GH[n0] is not None:
                A0,B0,u0=GH[n0]
                if A0!=0:
                    eta,m,d=1/A0,B0/A0,u0-B0*B0/A0
                    eta,m,d=eta+kap,m-al,d-be/c
                    chk('rho 0,1 (eta,m,d)',(A,B,u)==(1/eta,m/eta,d+m*m/eta),n); cnt['D+1']=cnt.get('D+1',0)+1
                else:
                    chk('rho 0,1, A=0',(A,B,u)==(0,B0,u0-2*al*B0-kap*B0*B0-be/c),n)
                    chk('u_n<=u_{n0}',u<=u0,n); cnt['A=0']=cnt.get('A=0',0)+1
        if (r==b-1 or (r==2 and b>=4)) and inD(q):
            n0=q+1; aq=a[q]; sg,al,be=GW[q]
            ss,aa=(GW[q][0],GW[q][1]) if r==2 else (GW[q+1][0],GW[q+1][1])
            if b==3: ss,aa=Fr(0),Fr(0)
            tail=-aq*aq*sg*b/c-(aq*aq/c)*ss*Fr(b*(b-3),2)+aq*al*Fr(b+1,c)-be/c+(b-3)*(aq/c)*aa
            if n0==1: head=Fr(-2)
            else:
                A0,B0,u0=GH[n0]; head=u0-(B0+aq)**2/A0
                chk('head<=u_{q+1}',head<=u0,n)
            chk('rho 2,b-1',(A,B,u)==(0,-aq,head+tail),n); chk('tail<=0',tail<=0,n); cnt['res']=cnt.get('res',0)+1
    # --- Lemma (vii): runs; Lemma on D+1: sums along the chain; inequality (per interval) and chi<0
    for m in range(1,NM+1):
        if m%b==0 or GW[m] is None: continue
        j=0
        while b**j*m<=NM:
            S2,A2,B2=GW[b**j*m]
            chk('run sigma,alpha',(S2,A2)==(Fr(c*b**j,b**(j+1)-1),c*GW[m][1]/(b**(j+1)-1)),m,j)
            if j>=1: chk('run beta',B2==-c*c*GW[m][1]**2/((b**j-1)*(b**(j+1)-1)),m,j)
            j+=1
    for n in range(b,NM+1):
        if not inD(n-1): continue
        chain=[]; x=n
        while x>1:
            q,r=divmod(x,b); chain.append((q,r)); x=q+r
        chain.reverse()
        chk('chain start',chain[0]==(1,0),n)
        eta=Fr(b,2)*sum(GW[q][0] for q,r in chain); mu=1-sum(GW[q][1] for q,r in chain); xi=-sum(GW[q][2] for q,r in chain)/c
        A,B,u=GH[n]
        chk('sums',(1/A,B/A,u-B*B/A)==(eta,mu,xi),n)
        runs=[]
        for i,(q,r) in enumerate(chain):
            if i==0 or r!=chain[i-1][1]: runs.append([q])
            else:
                chk('q_i=b q_{i-1}',q==b*chain[i-1][0],n); runs[-1].append(q)
        for k,I in enumerate(runs):
            SI=sum(GW[q][0] for q in I); AI=sum(GW[q][1] for q in I)-(1 if k==0 else 0); BI=sum(GW[q][2] for q in I)
            chk('per interval',BI>0 and AI>=0 and AI*AI/SI<=Fr(9,10)*Fr(b,2*c)*BI,n,k)
        cnt['chains']=cnt.get('chains',0)+1
    print('b=%d, n<=%d: cases %s; %s'%(b,NM,cnt,'no failures' if not fails else 'FAILURES %s'%fails[:8]))
if __name__=='__main__':
    for b,NM in ((3,84),(4,70),(5,80),(6,50),(7,60)): run(b,NM)
