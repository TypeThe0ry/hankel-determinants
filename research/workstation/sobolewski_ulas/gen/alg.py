import sys
sys.path.insert(0,'/data/projects/math/sobolewski_ulas')
from roots import numer, rk, z
from flint import fmpz_poly
from collections import defaultdict
NMAX=int(sys.argv[1]); DEG=int(sys.argv[2]); seen=defaultdict(list)
def is_cyclo(f):
    # f | z^m-1 for some small m, or f = z
    if f.degree()==1 and f.coeffs()[0]==0: return True
    for m in range(1,40):
        if ((z**m-1) % f)==0 if False else (fmpz_poly((z**m-1).coeffs()) .gcd(f).degree()==f.degree()): return True
    return False
for n in range(2,NMAX+1):
    P,rs=numer(n)
    for f,e in P.factor()[1]:
        if f.degree()<=DEG and not is_cyclo(f): seen[(f.degree(),str(f))].append(n)
for (d,f),ns in sorted(seen.items()):
    print(d,'|',f,'| count',len(ns),'| n:',ns[:14],'...' if len(ns)>14 else '')
