import sys; sys.path.insert(0,'.')
from h import *
import pickle, collections
from flint import nmod_mat, nmod_poly
a=seq(1<<15); x=[c&1 for c in a]
(wins,)=pickle.load(open('win.pkl','rb'))
ct=collections.Counter()
X1=nmod_poly([1,1],2)
for n0,m0,g,_ in wins:
    l=n0-1
    if l<1 or l>60 or g<3 or m0-l<0: continue
    k=m0-l
    A=nmod_mat(l,l,[x[k+i+s] for i in range(l) for s in range(l)],2); b=nmod_mat(l,1,[x[k+i+l] for i in range(l)],2)
    q=[int(c) for c in A.solve(b).entries()]+[1]
    Q=nmod_poly(q,2); e=0
    while Q.degree()>0 and int(Q(1))==0: Q=Q//X1; e+=1
    c=[int(v) for v in Q.coeffs()]
    # strip power of z (reversal artefact)
    zp=0
    while c and c[0]==0: c=c[1:]; zp+=1
    sq=all(c[i]==0 for i in range(1,len(c),2))
    ct[("EXP",e)]+=1
    ct[('exp of (1+z): '+('2' if e==2 else ('odd>=3' if e%2 and e>=3 else 'OTHER %d'%e)),'cofactor square' if sq else 'cofactor NOT square','z-power parity %d'%(zp%2))]+=1
for k,v in sorted(ct.items()): print(k,v)
