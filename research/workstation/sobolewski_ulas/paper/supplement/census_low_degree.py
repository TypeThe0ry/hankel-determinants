# Census: irreducible factors of degree <= DEG of the numerator of R_n(z) (z = t/2), 2 <= n <= NMAX,
# other than z and factors of z^m - 1 (these correspond to t = 0 and t = 2*zeta, excluded in (2.2)).
# Usage: python3 census_low_degree.py NMAX DEG     (paper: 4096 3)
import sys
from roots import numer, z
from collections import defaultdict
NMAX=int(sys.argv[1]); DEG=int(sys.argv[2]); seen=defaultdict(list)
def trivial(f):
    if f.degree()==1 and f.coeffs()[0]==0: return True
    return any((z**m-1).gcd(f).degree()==f.degree() for m in range(1,40))
for n in range(2,NMAX+1):
    P,rs=numer(n)
    for f,e in P.factor()[1]:
        if 1<=f.degree()<=DEG and not trivial(f): seen[(f.degree(),str(f))].append(n)
for (d,f),ns in sorted(seen.items()):
    print(d,'|',f,'| count',len(ns),'| n:',ns[:14],'...' if len(ns)>14 else '')
