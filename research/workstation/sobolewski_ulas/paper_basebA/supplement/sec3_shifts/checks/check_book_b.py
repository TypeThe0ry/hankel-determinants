# Lemma book (general b) by brute force over 1<=n<N, 0<=k<N: in every case not HH(n,n+k) the listed consequences hold.
# usage: python check_book_b.py b N
import sys
b=int(sys.argv[1]); N=int(sys.argv[2]); c=b-1
from functools import lru_cache
def inI(x,l,kind):
    L=b**(l-1); r=x%(b**l)
    lo,hi={'D':(L+1,c*L-1),'G':(L,c*L-1),'T':(L+1,c*L),'H':(L+2,c*L-1)}[kind]
    return lo<=r<=hi
@lru_cache(None)
def XY(X,Y,x,y):
    if x<=0: return False
    l=1
    while b**(l-1)<=max(x,y)+1:
        if inI(x,l,X) and inI(y,l,Y): return True
        l+=1
    return False
def inn(k,n): return (not XY('T','T',n,n+k)) or (not XY('H','H',n,n+k))
def Pq(j,q):
    if q==0: return True
    A=(not XY('D','D',q,q+j)) and (not XY('H','H',q+1,q+j+2))
    B=(not XY('D','D',q+1,q+j+1)) and (not XY('H','H',q,q+j+1))
    if (not XY('G','G',q,q+j)) and (not XY('D','D',q,q+j+1)): return True
    if A!=B: return True
    return A and B and not XY('T','T',q,q+j+1) and not XY('T','T',q+1,q+j+2) and not XY('D','D',q,q+j+1)
bad=0; seen=set()
for n in range(1,N):
  for k in range(0,N):
    if (n,k)==(1,0) or XY('H','H',n,n+k): continue
    j,tau=divmod(k,b); q,rho=divmod(n,b); mu=b-tau
    need=[]
    if tau==0:
      if rho in (0,1): need=[not XY('D','D',q,q+j), inn(j,q+rho)]; case='a01'
      elif rho in (2,b-1): need=[not XY('G','G',q,q+j)]; case='a2'
      else: need=[False]; case='a-zero'
    else:
      if rho==0: need=[not XY('D','D',q,q+j), tau<2 or not XY('D','D',q,q+j+1), inn(j+1,q)]; case='th0'
      elif rho==1 or rho==mu:
        need=[Pq(j,q), tau<2 or not XY('D','D',q,q+j+1)]
        if rho==1 and mu>=2: need.append(not XY('D','D',q,q+j))
        if rho==mu and mu>=2: need.append(not XY('D','D',q+1,q+j+1))
        case='P'
      elif tau>=2 and rho==mu+1: need=[not XY('D','D',q+1,q+j+1), not XY('D','D',q,q+j+1), inn(j+1,q+1)]; case='th1'
      elif mu>=3 and rho in (2,mu-1): need=[not XY('G','G',q,q+j), not XY('D','D',q,q+j+1)]; case='mid'
      elif tau>=3 and rho in (mu+2,b-1): need=[not XY('G','G',q,q+j+1), not XY('D','D',q+1,q+j+1)]; case='tz'
      else: need=[False]; case='zero'
    seen.add(case)
    if not all(need): bad+=1; print('FAIL',n,k,case,need) if bad<10 else None
print(b,'bad',bad,sorted(seen))
