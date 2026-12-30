import sys, flint, itertools, pickle
from flint import fmpz_poly, fmpq_poly
L=int(sys.argv[1])
t=fmpq_poly([0,1])
R=L
den=[None]+[t**l-2**l for l in range(1,R+1)]
D=fmpq_poly([1])
for l in range(1,R+1): D*=den[l]
Dz=fmpz_poly([int(c) for c in D.numer().coeffs()])
# V_r * D as polynomials
VD={}
for r in range(1,R+1):
    s=fmpq_poly([0])
    for lam in range(1,r+1):
        s+= t**(r-lam)*2**(lam-1)*(D/den[lam])  # exact division
    VD[r]=s
def comps(n):
    if n==0: yield (); return
    for f in range(1,n+1):
        for rest in comps(n-f): yield (f,)+rest
def primitive(c):
    k=len(c)
    for d in range(1,k):
        if k%d==0 and c==c[:d]*(k//d): return False
    return True
bad=set()
def isbad(f):
    # cyclotomic or twice-cyclotomic, or divides D
    if Dz % f ==0 if False else False: pass
    return False
facmap={}
for n in range(1,L+1):
    for c in comps(n):
        if not primitive(c): continue
        s=fmpq_poly([0]); p=0
        for r in c:   # c listed from low end
            s+= t**p*VD[r]; p+=r
        num=fmpz_poly([int(x) for x in (s*s.denom()).numer().coeffs()]) if False else s.numer()
        if num==0: print('identically zero',c); continue
        _,fl=num.factor()
        for f,e in fl:
            if f.degree()<1: continue
            # skip factors of D (t^l - 2^l family) and cyclotomic
            if Dz % f == 0: continue
            if f.is_cyclotomic(): continue
            key=tuple(int(x) for x in f.coeffs())
            facmap.setdefault(key,[]).append(c)
    print('done n',n,len(facmap),flush=True)
pickle.dump(facmap,open('facmap_%d.pkl'%L,'wb'))
multi={k:v for k,v in facmap.items() if len(v)>1}
print('factors shared by >1 primitive composition:',len(multi))
for k,v in sorted(multi.items(),key=lambda kv:len(kv[0]))[:40]: print(len(k)-1,k[:8],v[:6])
