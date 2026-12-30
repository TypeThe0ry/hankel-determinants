exec(open('phiz.py').read().split('C=Counter()')[0])
from collections import Counter
def Tfac(k,n):
    j,tau=divmod(k,3); q,rho=divmod(n,3)
    if tau==0: return {0:[('D',j,q),('D',j,q),('T',j,q)],1:[('D',j,q),('D',j,q),('T',j,q+1)],2:'zero'}[rho]
    if tau==1: return {0:[('D',j,q),('D',j,q),('T',j+1,q)],1:[('D',j,q),('G',j,q),('D',j+1,q)],2:[('D',j,q+1),('G',j,q),('D',j+1,q)]}[rho]
    return {0:[('D',j+1,q),('D',j,q),('T',j+1,q)],1:[('D',j+1,q),('D',j+1,q),('G',j,q)],2:[('D',j+1,q),('D',j,q+1),('T',j+1,q+1)]}[rho]
val=lambda f:{'D':Dw,'G':Gw,'T':Th}[f[0]](f[1],f[2])
C=Counter()
for k in range(1,22):
  for n in range(1,50):
    t=Th(k,n); fs=Tfac(k,n)
    if fs=='zero': C[('z',k<3,t==0)]+=1; continue
    p=1
    for f in fs: p*=val(f)
    if p==0: C[('p0',k<3,t==0)]+=1; continue
    r=abs(t)/abs(p) if t!=0 else 0
    ok = t!=0 and int(r)==r and (int(r)&(int(r)-1))==0
    C[('ok' if ok else 'BAD',k<3)]+=1
print(C)
