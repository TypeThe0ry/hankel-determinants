# shift 3 case (ii): deep recursion over q in D (no big matrices). Prints worst ratio mu^2/(theta*(-xi)) and auxiliary sups.
import sys
from fractions import Fraction as Fr
from flint import fmpq_mat
b=int(sys.argv[1]); LEN=int(sys.argv[2]); c=b-1
def s(m):
    t=0
    while m>0: t+=m%b; m//=b
    return t
def w(m):
    t=1
    while m%b==0: m//=b; t+=1
    return t
F=lambda x: Fr(int(x.p),int(x.q))
def gram(n,f):
    I=fmpq_mat(n,n,[f(i,j) for i in range(n) for j in range(n)]).inv()
    return (sum(F(I[i,j]) for i in range(n) for j in range(n)), sum(F(I[0,j]) for j in range(n)))
def nu(m):
    k=0
    while m%b==0: m//=b; k+=1
    return k
sig=lambda k: Fr(c*b**k,b**(k+1)-1)
q=c
(sq,aq)=gram(q,lambda i,j:w(i+j+1)); (s1,a1)=gram(q+1,lambda i,j:w(i+j+1))
a=(a1-aq)/(s1-sq)
thq=1/gram(q,lambda i,j:s(i+j+1))[0]; th1=1/gram(q+1,lambda i,j:s(i+j+1))[0]
# state: q, alpha_q, alpha_{q+1}, a_q, u, th_q, th_{q+1}
st0=(q,aq,a1,a,Fr(0),thq,th1)
worst=[0,None]; sup={'cu2/R':0,'u/R':0,'Om2':0,'c2':0,'u':0,'ubm':0,'Rmin':99,'c1':0,'eps':0}
def visit(st,depth):
    q,al,al1,a,u,thq,th1=st
    sq=sig(nu(q)); s1=sig(nu(q+1)); D=s1-sq
    com=(al/a)*((th1-thq)/D+c+2*c*u)
    th_n1=(c-Fr(b,2)*sq)+th1+com
    th_nb=(c+Fr(b-2,2)*s1-c*sq)+th1+com
    for n,th,ap in ((b*q+1,th_n1,al),(b*q+b-1,th_nb,al1)):
        mu=-al*u-(b-2)*ap/c; R=mu*mu*c/(th*a*ap)
        if R>worst[0]: worst[0]=R; worst[1]=n
    sup['cu2/R']=max(sup['cu2/R'],c*u*u*al/a); sup['u/R']=max(sup['u/R'],u*al/a)
    sup['Om2']=max(sup['Om2'],c*al*al*u*u/(a*al1)); sup['Rmin']=min(sup['Rmin'],a/al); sup['eps']=max(sup['eps'],al1/a)
    if q%b: sup['ubm']=max(sup['ubm'],u)
    t1=(c-Fr(b,2)*sq); t2=(c+Fr(b-2,2)*s1-c*sq)
    sup['c1']=max(sup['c1'],c*al*u*u/(a*(t1+th1)))
    sup['c2']=max(sup['c2'],(c*al*al*u*u)/(a*al1*(t2+th1-Fr((b-2)**2,c))))
    if depth==LEN: return
    lam=1+b*sq; lam1=1+b*s1
    # child q0=bq: q0+1=bq+1
    visit((b*q, al/lam, a, lam*a-al, lam*(u+1), thq+c-Fr(b,2)*sq, th_n1),depth+1)
    # child qc=bq+b-1: qc+1=b(q+1)
    visit((b*q+c, a, al1/lam1, lam1*a-al1, (al*u+al1)/a, th_nb, th1+c-Fr(b,2)*s1),depth+1)
visit(st0,1)
print({k:round(float(v),4) for k,v in sup.items()});print('b=%d digits<=%d: worst ratio %.5f at n=%d (base b: %s); sup c*u^2*alpha/a=%.4f sup u*alpha/a=%.4f'%(b,LEN,float(worst[0]),worst[1],''.join(str((worst[1]//b**i)%b) for i in range(40) if b**i<=worst[1])[::-1],float(sup['cu2/R']),float(sup['u/R'])))
