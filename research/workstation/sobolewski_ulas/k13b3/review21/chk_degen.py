import sys
sys.path.insert(0, '/data/projects/math/sobolewski_ulas/k13b3/review21')
from base import *
for u in range(1, 30):
    if inD(u) or inD(u+1): continue
    q = 3*u
    for mu in (1, 2):
        for x in (Fr(1), Fr(5, 2), Fr(3)):
            Pv = P(6, 5, q, mu, x)
            if inD(u-1):
                f = D(5, 3*u) * h(6, 3*u+1); tag = 'deg1'
            elif inD(u+2):
                f = C * D(5, 3*u+1) * h(6, 3*u); tag = 'deg2'
            else:
                continue
            print(tag, 'u', u, 'mu', mu, 'x', x, 'P==formula', Pv == f, 'nonzero', f != 0,
                  'G1_u', G(1, u), 'G5_3u', G(5, 3*u))
