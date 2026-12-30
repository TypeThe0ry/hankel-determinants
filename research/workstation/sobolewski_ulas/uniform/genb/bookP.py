import sys
b=int(sys.argv[1]); N=int(sys.argv[2]); c=b-1
def inI(x,l,kind):
    L=b**(l-1); r=x%(b**l)
    lo,hi={'D':(L+1,c*L-1),'G':(L,c*L-1),'T':(L+1,c*L),'H':(L+2,c*L-1)}[kind]
    return lo<=r<=hi
def XY(X,Y,x,y):
    if x<=0: return False
    l=1
    while b**(l-1)<=max(x,y)+1:
        if inI(x,l,X) and inI(y,l,Y): return True
        l+=1
    return False
bad=0
for q in range(1,N):
  for j in range(0,N):
    phi0 = XY('G','G',q,q+j) or XY('D','D',q,q+j+1)
    if not phi0: continue
    A = (not XY('D','D',q,q+j)) and (not XY('H','H',q+1,q+j+2))
    Bc= (not XY('D','D',q+1,q+j+1)) and (not XY('H','H',q,q+j+1))
    last = A and Bc and not XY('T','T',q,q+j+1) and not XY('T','T',q+1,q+j+2) and not XY('D','D',q,q+j+1)
    Pc = (A!=Bc) or last
    hyps={'H1':not XY('D','G',q,q+j),'H2':not XY('G','D',q,q+j+1),'H3':not XY('D','D',q,q+j+1)}
    for k,v in hyps.items():
      if v and not Pc: bad+=1; print('FAIL',k,q,j,A,Bc) if bad<20 else None
print(b,'bad',bad)
