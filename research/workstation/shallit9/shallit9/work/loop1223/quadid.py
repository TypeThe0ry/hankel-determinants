import sys; sys.path.insert(0,'../loop1219')
from h import seq
import random
a=seq(4096); b=[x+2 for x in a]
q=[28,7,-13,14,-30,-29,7,13,27,-3,-19]; d=len(q)-1
Qb=lambda y: sum(q[c]*b[y+c] for c in range(d+1))
print('Q annihilates a+2 at', [y for y in range(170,215) if Qb(y)==0])
p0={1:1,2:2,3:1,4:3}
# identity: sum_c (-1)^c q_c (Q x)_{2j+c} = (R(T) pi0(x))_j, R(X^2)=Q(X)Q(-X), for x=a+t (pi0(x)=pi0(a)+t)
R=[0]*(d+1)
for c in range(d+1):
    for e in range(d+1):
        if (c+e)%2==0: R[(c+e)//2]+=(-1)**c*q[c]*q[e]
ok=True
for t in [0,2,-3]:
    x=[v+t for v in a]; px=[p0[v]+t for v in a]
    for j in range(80,120):
        lhs=sum((-1)**c*q[c]*sum(q[e]*x[2*j+c+e] for e in range(d+1)) for c in range(d+1))
        rhs=sum(R[g]*px[j+g] for g in range(d+1))
        ok&=(lhs==rhs)
print('identity holds:',ok,'R=',R)
js=[j for j in range(0,150) if all(2*j+c in range(189,200) for c in range(d+1))]
print('usable j for a+2 window:',js)
