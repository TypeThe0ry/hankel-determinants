exec(open('phiz.py').read().split('C=Counter()')[0])
from fractions import Fraction as Fr
def hh(k,n): return 1 if n==0 else flint.fmpz_mat(n,n,[s3(i+j+k) for i in range(n) for j in range(n)]).det()
for m in range(1,6):
  for q in range(0,9):
    d,e=Dw(m-1,q),Dw(m-1,q+1); T0,T1=Th(m,q),Th(m,q+1); G=Gw(m-1,q)
    Phi=d*T1+2*e*T0
    if G==0: continue
    print(m,q,'Psi',Phi//G if Phi%G==0 else Fr(int(Phi),int(G)),'gam',gam(m,q),'gam-1',gam(m-1,q) if m>1 else '-','T0T1',T0,T1,'d e',d,e,'G',G,'h',hh(m,q),hh(m,q+1))
