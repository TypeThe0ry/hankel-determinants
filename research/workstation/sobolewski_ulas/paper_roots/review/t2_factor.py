# Factor H(n,t) (Bareiss over Z[t], independent of run formula) and test Thm 1 / Cor 2 / Cor 3 on every factor.
import sys, pickle; sys.path.insert(0,'.')
from common import *
from fractions import Fraction as Fr
N0=int(sys.argv[1])
allfac={}; lin=set(); viol=0; Hs={}
for n in range(2,N0+1):
    h=H(n); Hs[n]=h
    c,fl=h.factor()
    assert abs(int(h.coeffs()[-1]))==1, ('not monic',n)
    for f,e in fl:
        if f==T: continue
        co=[int(x) for x in f.coeffs()]; d=f.degree()
        key=tuple(co); allfac.setdefault(key,[]).append((n,e))
        if d==1: lin.add(Fr(-co[0],co[1]))
        rv=root_vals(co)
        c0=abs(co[0]); k=v2(c0)
        ok = abs(co[-1])==1 and c0==2**k and k<=d and set(rv)<= {Fr(0),Fr(1,2),Fr(1)} \
             and rv.get(Fr(1,2),0)%2==0 and k==rv.get(Fr(1,2),0)//2+rv.get(Fr(1),0)
        if not ok: viol+=1; print('VIOLATION',n,f,rv)
    print(n,'deg',h.degree(),'nfactors',len(fl),flush=True)
pickle.dump({n:[int(x) for x in h.coeffs()] for n,h in Hs.items()},open('H_upto_%d.pkl'%N0,'wb'))
print('H(4,t) =',Hs[4].factor())
print('H(3,-1) =',Hs[3](-1),' H(8,-2) =',Hs[8](-2), ' H(8,2)=',Hs[8](2),' H(8,0)=',Hs[8](0))
print('rational roots (nonzero) over n<=%d:'%N0, sorted(lin))
print('distinct irreducible factors other than t:',len(allfac),' violations',viol)
from collections import Counter
vc=Counter()
for key in allfac:
    for v,c in root_vals(list(key)).items(): vc[v]+=c
print('root valuation counts over distinct factors:',dict(vc))
