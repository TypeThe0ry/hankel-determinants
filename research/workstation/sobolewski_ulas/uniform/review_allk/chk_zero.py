import sys; sys.path.insert(0,'.')
from rc import *
from collections import Counter
KM=int(sys.argv[1]); NM=int(sys.argv[2])
def inint(x,l,lo_off,hi_off):
    P=3**l; r=x%P; return 3**(l-1)+lo_off<=r<=2*3**(l-1)+hi_off
def rule(n,k,hi_off):
    l=1
    while 3**(l-1)<=n+k+3:
        if inint(n,l,1,hi_off) and inint(n+k,l,1,hi_off): return True
        l+=1
    return False
c=Counter(); bad=[]
for t in range(0,KM+1):
  for n in range(1,NM+1):
    z=D(t,n)==0; pr=rule(n,t,-1)
    c[('D',z==pr)]+=1
    if z!=pr and len(bad)<10: bad.append(('D',t,n,z))
for k in range(1,KM+1):
  for n in range(1,NM+1):
    z=T(k,n)==0; pr=rule(n,k,0)
    c[('T',z==pr)]+=1
    if z!=pr and len(bad)<20: bad.append(('T',k,n,z))
print(c,bad)
# T zeros with k not 0 mod 3 and nonzero outer D-factor (red7all/red8all)
ex=[]
for k in range(4,KM+1):
  j,e=divmod(k,3)
  if e==0: continue
  for n in range(1,NM+1):
    if T(k,n)!=0: continue
    q,rho=divmod(n,3)
    if e==1: fac={0:D(j,q),1:D(j,q),2:D(j,q+1)}[rho]
    else: fac={0:D(j+1,q)*D(j,q),1:D(j+1,q),2:D(j+1,q)*D(j,q+1)}[rho]
    if fac!=0 and len(ex)<12: ex.append((k,n,rho))
print('T^{(k)}_n=0, k not 0 mod 3, outer factor nonzero:',ex)
