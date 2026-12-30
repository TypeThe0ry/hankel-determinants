from h import *
from flint import nmod_poly
r={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}
def sig(c,j):
    w=[c]
    for _ in range(j): w=[y for x in w for y in r[x]]
    return w
def order(p):
    # order of (1+x) in p over F2
    if p.is_zero(): return None
    y=nmod_poly([1,1],2); e=0
    while True:
        q,rm=divmod(p,y)
        if not rm.is_zero(): return e
        p=q;e+=1
for j in range(1,15):
    U={c:nmod_poly([x%2 for x in sig(c,j)],2) for c in (1,2,3,4)}
    row=[order(U[c]) for c in (1,2,3,4)]
    W=U[2]+U[4]
    print(j,row,'2^(j-3)=',2**(j-3) if j>=3 else 0,'ord(U2+U4)=',order(W),'2^(j-1)=',2**(j-1))
