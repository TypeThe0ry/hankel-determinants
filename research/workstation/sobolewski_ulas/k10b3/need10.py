def inD(x):
    if x<0: return False
    while x:
        if x%3 not in (0,2): return False
        x//=3
    return True
from collections import defaultdict
cls=defaultdict(set)
for n in range(1,30000):
    if not any(inD(e) for e in range(n-2,n+11)): continue
    q,rho=divmod(n,3)
    u,rr=divmod(q,3)
    key=(rho,rr)
    lab=tuple(o for o in range(-4,5) if inD(u+o))
    cls[key].add(lab)
for k in sorted(cls): print(k, sorted(cls[k]))
