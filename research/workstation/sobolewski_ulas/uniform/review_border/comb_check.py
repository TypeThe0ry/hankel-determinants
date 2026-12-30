"""Pure combinatorics of Thm zeros: (1) digit reductions, (2) RHS(n,t) == OR of factor predicates
from the tables of Lemmas Wall/Gall, (3) auxiliary facts per level."""
import sys
from common import pred, inI
NM=int(sys.argv[1])
def P(kind,s,q): return pred(kind,q,s)   # script-D(s,q)
bad=[]
for t in range(NM):
    s,tau=divmod(t,3)
    for n in range(1,NM):
        q,rho=divmod(n,3)
        a0=(s,q);a1=(s,q+1);b0=(s+1,q)
        Dfac={ (0,0):[('D',a0)], (0,1):[('G',a0),('D',a0)], (0,2):[('G',a0),('D',a1)],
               (1,0):[('D',a0),('D',b0)], (1,1):[('G',a0),('D',b0)], (1,2):[('D',a1),('D',b0)],
               (2,0):[('D',a0),('D',b0)], (2,1):[('D',a1),('D',b0)], (2,2):[('G',b0),('D',a1)]}[tau,rho]
        Gfac={ (0,0):[('G',a0),('D',a0)], (0,1):None, (0,2):[('G',a0),('D',a1)],
               (1,0):[('G',a0),('D',a0),('D',b0)], (1,1):[('G',a0),('D',a1),('D',b0)], (1,2):[('G',b0),('D',a1)],
               (2,0):[('G',a0),('D',b0)], (2,1):[('G',b0),('D',b0),('D',a1)], (2,2):[('G',b0),('D',(s+1,q+1)),('D',a1)]}[tau,rho]
        lhsD=pred('D',n,t); rhsD=any(P(k,*a) for k,a in Dfac)
        lhsG=pred('G',n,t); rhsG=True if Gfac is None else any(P(k,*a) for k,a in Gfac)
        if lhsD!=rhsD: bad.append(('D',t,n))
        if lhsG!=rhsG: bad.append(('G',t,n))
print('recursion mismatches', len(bad), bad[:10])
# digit reductions
bad2=0
for l in range(2,8):
    for n in range(0,3**l):
        q,rho=divmod(n,3)
        if inI(n,l,'G')!=inI(q,l-1,'G'): bad2+=1
        if inI(n,l,'D')!=(inI(q,l-1,'D') if rho==0 else inI(q,l-1,'G')): bad2+=1
print('digit-reduction mismatches', bad2)
# aux facts per level
for l in range(1,6):
    f1=all(inI(x-1,l,'G') and inI(x,l,'G') for x in range(3**l) if inI(x,l,'D'))
    f2=all(inI(x,l,'D') or inI(x+1,l,'D') for x in range(3**l) if inI(x,l,'G'))
    print('level',l,'x in ID => x,x-1 in IG:',f1,' x in IG => x or x+1 in ID:',f2)
