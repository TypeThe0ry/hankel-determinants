from flint import fmpz_poly
from common import runpos
import sys
NMAX=int(sys.argv[1])
t=fmpz_poly([0,1])
cache={}
def tr(r):
    if r not in cache: cache[r]=t**r-fmpz_poly([2**r])
    return cache[r]
# factors whose roots are 2*zeta: divisors of t^r-2^r
def is2zeta(f):
    d=f.degree()
    for r in range(1,200):
        q,rem=divmod(tr(r),f)
        if rem==0: return True
    return False
found={}
for n in range(2,NMAX+1):
    r=runpos(n-1)
    rs=sorted(set(r))
    D=fmpz_poly([1])
    for x in rs: D*=tr(x)
    P=fmpz_poly([0])
    for k,x in enumerate(r):
        q,rem=divmod(D,tr(x)); assert rem==0
        P+= t**k*(2**x)*q
    c,facs=P.factor()
    for f,e in facs:
        if f.degree()<=3 and f!=t:
            key=str(f)
            found.setdefault(key,[]).append(n)
res={}
for key,ns in found.items():
    pass
import re
out=[]
for key,ns in found.items():
    out.append((key,len(ns),ns[:12]))
for o in sorted(out,key=lambda x:(len(x[0]),x[0])): print(o)
