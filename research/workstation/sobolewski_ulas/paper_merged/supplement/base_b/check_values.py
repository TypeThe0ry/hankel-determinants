# Exact check (integer weights) of the value recursions of Section 6 (absolute values) and of the
# closed forms for sigma and eta (with sign).
import sys, random
from fractions import Fraction as Fr
from flint import fmpz_mat
b=int(sys.argv[1]); NM=int(sys.argv[2]); random.seed(11)
w=[random.randrange(-9,10) or 3 for _ in range(60)]
def nu(m):
    v=0
    while m%b==0: m//=b; v+=1
    return v
def det(rows):
    n=len(rows)
    return 1 if n==0 else int(fmpz_mat(n,n,[x for r in rows for x in r]).det())
def L(k,r): return w[k+r]-b**r*w[k]
def g(k,v): return w[k+v+1]-(b-1)*sum(w[k+1:k+v+1])-b*w[k]
def s(k,m):
    r=0;j=0
    while m: r+=(m%b)*w[k+j]; m//=b; j+=1
    return r
from functools import lru_cache
@lru_cache(None)
def P(k,n): return det([[g(k,nu(i+j+1)) for j in range(n)] for i in range(n)])
@lru_cache(None)
def P1(k,n): return det([[g(k,nu(i+j+1))+1 for j in range(n)] for i in range(n)])
@lru_cache(None)
def T(k,n): return det([[g(k,nu(i+j+1)) for j in range(n)]+[1] for i in range(n+1)])
@lru_cache(None)
def H(k,n): return det([[s(k,i+j) for j in range(n)] for i in range(n)])
@lru_cache(None)
def S(k,n): return -det([[s(k,i+j) for j in range(n)]+[1] for i in range(n)]+[[1]*n+[0]])
def inD(n):
    while n:
        if n%b not in (0,b-1): return False
        n//=b
    return True
def runs_eta(k,d):   # closed form for eta_k(d+1)
    dig=[]; x=d
    while x: dig.append(x%b); x//=b
    tot=Fr(0)
    for i in range(len(dig)):
        r=1
        while i+r<len(dig) and dig[i+r]==dig[i]: r+=1
        tot+=Fr(w[k+i]**2*b**(r-1), L(k+i,r))
    return -Fr(b*(b-1),2)*tot
bad=0
def chk(name,k,n,x,y):
    global bad
    if abs(x)!=abs(y): bad+=1; print('FAIL',name,k,n,x,y)
for k in (0,1,2):
  for n in range(1,NM+1):
    q,rho=divmod(n,b)
    if inD(n) or inD(n-1):
        j=nu(n)
        if Fr(P1(k,n)-P(k,n),P(k,n))!=Fr(b**j,L(k,j+1)): bad+=1; print('FAIL sigma',k,n)
        if rho==0: chk('P0',k,n,P(k,n)*L(k+1,nu(q)+1),P(k+1,q)**b*L(k,nu(q)+2))
        elif rho==1: chk('P1',k,n,P(k,n),L(k,1)*P(k+1,q)**(b-2)*T(k+1,q)**2)
        else: chk('Pb',k,n,P(k,n),L(k,1)*P(k+1,q+1)**(b-2)*T(k+1,q)**2)
    else: chk('Pz',k,n,P(k,n),0)
    if inD(n):
        if rho==0: chk('T0',k,n,T(k,n),P(k+1,q)**(b-1)*T(k+1,q))
        else: chk('Tb',k,n,T(k,n),P(k+1,q+1)**(b-1)*T(k+1,q))
    else: chk('Tz',k,n,T(k,n),0)
    if n>=2:
        if inD(n-1):
            chk('S',k,n,S(k,n),P(k,q)**(b-1)*S(k+1,q+(1 if rho else 0)))
            if Fr(H(k,n),S(k,n))!=runs_eta(k,n-1): bad+=1; print('FAIL eta',k,n,Fr(H(k,n),S(k,n)),runs_eta(k,n-1))
        else: chk('Sz',k,n,S(k,n),0)
        if inD(n) and rho==0: chk('Hd0',k,n,H(k,n),P(k,q)**(b-1)*H(k+1,q))
        elif inD(n) and rho==b-1: chk('Hdb',k,n,H(k,n),w[k]**2*P(k,q+1)**(b-3)*T(k,q)**2*S(k+1,q+1) if b>3 else w[k]**2*T(k,q)**2*S(k+1,q+1))
        elif inD(n-2) and rho==2 and b>=4: chk('H2',k,n,H(k,n),w[k]**2*P(k,q)**(b-3)*T(k,q)**2*S(k+1,q+1))
        elif inD(n-2) and rho==1: chk('Hd2',k,n,H(k,n),P(k,q)**(b-1)*H(k+1,q+1))
        elif not inD(n-1) and not (inD(n-2) and b==3): chk('Hz',k,n,H(k,n),0)
print('base',b,'n<=',NM,'levels 0..2, failures',bad)
