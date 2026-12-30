# Proposition 5.9 at orders q in D that end in the digit 0 (Remark 5.10): the signs of the three terms,
# the position of r_q, and theta_n > tau + theta_{q+1} for n = bq+1 and n = bq+b-1.  Exact arithmetic.
from flint import fmpz_mat
from fractions import Fraction as Fr
def run(b,qs):
    c=b-1
    def s(m):
        t=0
        while m>0: t+=m%b; m//=b
        return t
    def w(m):
        k=1
        while m%b==0: m//=b;k+=1
        return k
    def dS(n,f):
        M=fmpz_mat(n,n,[f(i+j) for i in range(n) for j in range(n)]); D=int(M.det())
        return D,int((M+fmpz_mat(n,n,[1]*(n*n))).det())-D
    def bord(q,f):
        return int(fmpz_mat(q+1,q+1,[(f(i+j) if j<q else 1) for i in range(q+1) for j in range(q+1)]).det())
    H=lambda x:s(x+1); Wf=lambda x:w(x+1)
    for q in qs:
        h,T=dS(q,H); h1,T1=dS(q+1,H); D,S=dS(q,Wf); D1,S1=dS(q+1,Wf); g=bord(q,Wf); gm=bord(q,H)
        dl=Fr(D1,D); r=Fr(D*T1,c*D1*T); th=Fr(h,T); th1=Fr(h1,T1); om=Fr(g*gm*T,D)
        terms=(th-th1,-c*(Fr(S1,D1)-Fr(S,D)),-2*om/(dl*T*T))
        ok=dl>0 and r<=-2 and om>=0 and terms[0]<=0 and terms[1]<0 and terms[2]<=0
        lead=(T1*(th1+1), c*dl*T*(th+1))
        for rho,tt in ((1,1+Fr((b-2)*S,2*D)),(b-1,1+Fr((b-2)*S1,2*D1))):
            tau=tt+b-2-c*Fr(S,D); n=b*q+rho; hn,Tn=dS(n,H); thn=Fr(hn,Tn)
            ok=ok and tau>0 and thn==tau+th1+sum(terms)/(r+1) and thn>tau+th1
        print('b=%d q=%d: r_q=%.4f, signs of the three terms %s, leading terms of opposite sign: %s, all checks: %s'%(b,q,float(r),[(x>0)-(x<0) for x in terms],lead[0]*lead[1]<0,ok))
if __name__=='__main__':
    run(3,[6,18,24,54]); run(4,[12,48]); run(5,[20]); run(7,[42])
