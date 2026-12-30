# shift 3, case (ii): check identities r_q, upsilon recursion, theta formula against matrices, and print ratio pieces
import sys
from flint import fmpq_mat
from fractions import Fraction as Fr
b=int(sys.argv[1]); NM=int(sys.argv[2]); c=b-1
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
GW={n:gram(n,lambda i,j:w(i+j+1)) for n in range(NM+2)}
G1={n:gram(n,lambda i,j:s(i+j+1)) for n in range(1,NM+2)}
th=lambda n: 1/G1[n][0]
ups={}; alt={0:Fr(1)}; A={0:Fr(1)}
bad=[]; worst=0
for q in range(1,NM//b):
    if not inD(q): continue
    p,r=divmod(q,b)
    sq,aq,bq=GW[q]; s1,a1,b1=GW[q+1]; D=s1-sq; a=(a1-aq)/D; A[q]=a
    if p==0: ups[q]=Fr(0)
    elif r==0: ups[q]=(1+b*GW[p][0])*(ups[p]+1)
    else: ups[q]=(GW[p][1]*ups[p]+GW[p+1][1])/A[p]
    alt[q]=alt[p]-(GW[p][1] if r==0 else GW[p+1][1])
    if alt[q]!=-aq*ups[q] and p>0: bad.append(('alt',q))
    com=(aq/a)*((th(q+1)-th(q))/D+c+2*c*ups[q])
    for n,tau,ap in ((b*q+1,c-Fr(b,2)*sq,aq),(b*q+b-1,c+Fr(b-2,2)*s1-c*sq,a1)):
        if n>NM: continue
        if th(n)!=tau+th(q+1)+com: bad.append(('theta',n))
        mu=alt[q]-(b-2)*ap/c; xi=-a*ap/c
        chi=xi+mu*mu/th(n)
        if chi!=G1[n][2]: bad.append(('chi',n))
        R=mu*mu/(th(n)*-xi); worst=max(worst,R)
        print('n=%d q=%d ups=%s a_q=%s al_q=%s al_q+1=%s th_q=%s th_q+1=%s (thq+1-thq)/D=%s ratio=%.4f | ups*al_p/a=%.4f'%(n,q,ups[q],a,aq,a1,th(q),th(q+1),(th(q+1)-th(q))/D,R,float(ups[q]*ap/a)))
print('b',b,'bad',bad,'worst ratio',float(worst))
