import sys
from flint import fmpz_mat
def run(b,N,t):
    def nu(x):
        k=0
        while x%b==0: x//=b;k+=1
        return k
    def inD(x):
        if x<0: return False
        while x:
            if x%b not in (0,b-1): return False
            x//=b
        return True
    bad=[]
    for n in range(1,N):
        d=fmpz_mat(n,n,[1+nu(i+j+t+1) for i in range(n) for j in range(n)]).det()
        pred=any(inD(n+s) for s in range(-1,t+1))
        if (d!=0)!=pred: bad.append(n)
    return bad
for t in (4,5):
  for b,N in ((5,60),(6,50),(7,60),(8,50)):
    print('t',t,'b',b,'bad',run(b,N,t))
