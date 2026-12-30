import sys
from functools import lru_cache
def inI(x,l,lo): return lo(l)<=x%3**l<=2*3**(l-1)-1
def ZD(t,n): return n>0 and any(inI(n,l,lambda l:3**(l-1)+1) and inI(n+t,l,lambda l:3**(l-1)+1) for l in range(1,16))
def ZG(t,n): return n>0 and any(inI(n,l,lambda l:3**(l-1)) and inI(n+t,l,lambda l:3**(l-1)) for l in range(1,16))
def Dfac(t,n):
    s,tau=divmod(t,3); q,rho=divmod(n,3)
    return {(0,0):[('D',s,q)],(0,1):[('G',s,q),('D',s,q)],(0,2):[('G',s,q),('D',s,q+1)],
         (1,0):[('D',s,q),('D',s+1,q)],(1,1):[('G',s,q),('D',s+1,q)],(1,2):[('D',s,q+1),('D',s+1,q)],
         (2,0):[('D',s,q),('D',s+1,q)],(2,1):[('D',s,q+1),('D',s+1,q)],(2,2):[('G',s+1,q),('D',s,q+1)]}[(tau,rho)]
def Gfac(t,n):
    s,tau=divmod(t,3); q,rho=divmod(n,3)
    if (tau,rho)==(0,1): return 'zero'
    return {(0,0):[('G',s,q),('D',s,q)],(0,2):[('G',s,q),('D',s,q+1)],
      (1,0):[('G',s,q),('D',s,q),('D',s+1,q)],(1,1):[('G',s,q),('D',s,q+1),('D',s+1,q)],(1,2):[('G',s+1,q),('D',s,q+1)],
      (2,0):[('G',s,q),('D',s+1,q)],(2,1):[('G',s+1,q),('D',s+1,q),('D',s,q+1)],(2,2):[('G',s+1,q),('D',s+1,q+1),('D',s,q+1)]}[(tau,rho)]
Z=lambda f:(ZD if f[0]=='D' else ZG)(f[1],f[2])
N=int(sys.argv[1]); bad=0
for t in range(N):
  for n in range(1,N):
    zd=any(Z(f) for f in Dfac(t,n)); gf=Gfac(t,n); zg= True if gf=='zero' else any(Z(f) for f in gf)
    if zd!=ZD(t,n) or zg!=ZG(t,n):
      bad+=1
      if bad<10: print(t,n,zd,ZD(t,n),zg,ZG(t,n))
print('bad',bad)
