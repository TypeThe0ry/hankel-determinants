import sys
from flint import fmpq_mat, fmpq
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
def F(x): return Fr(int(x.p),int(x.q))
def gram(n,f):
    if n==0: return None
    M=fmpq_mat(n,n,[f(i,j) for i in range(n) for j in range(n)])
    if M.det()==0: return None
    I=M.inv()
    A=sum(F(I[i,j]) for i in range(n) for j in range(n)); B=sum(F(I[0,j]) for j in range(n)); return (A,B,F(I[0,0]))
GH={n:gram(n,lambda i,j:s(i+j)) for n in range(NM+2)}
GW={n:gram(n,lambda i,j:w(i+j+1)) for n in range(NM+2)}
if len(sys.argv)>3:
    for n in range(2,NM+1):
        if GH[n]: print('H',n,n%b,*GH[n], 'W',GW[n])
bad=0;cnt=0
for n in range(b,NM+1):
    q,r=divmod(n,b)
    if r>1 or not GH[n]: continue
    n0=q+r
    if not GH[n0] or not GW[q]: continue
    A,B,u=GH[n0]; sg,al,be=GW[q]
    pred=u-be/c-(2*al*B-A*al*al+Fr(b,2)*sg*B*B)/(1+Fr(b,2)*sg*A)
    cnt+=1; bad+= pred!=GH[n][2]
    if pred!=GH[n][2] and bad<4: print('mismatch',n,pred,GH[n][2])
print('b',b,'u formula cases',cnt,'bad',bad)
