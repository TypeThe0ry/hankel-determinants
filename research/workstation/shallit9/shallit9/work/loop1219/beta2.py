import sys; sys.path.insert(0,'.')
from h import *
import pickle, collections
from flint import nmod_mat, nmod_poly
a=seq(1<<15); x=[c&1 for c in a]
(wins,)=pickle.load(open('win.pkl','rb'))
print('win entries',len(wins),wins[:3])
ct=collections.Counter(); bz=collections.Counter(); ex=[]
for n0,m0,g,_ in wins:
    l=n0-1
    if l<1 or g<3 or l>60: continue
    k=m0-l
    if k<0: continue
    A=nmod_mat(l,l,[x[k+i+s] for i in range(l) for s in range(l)],2); b=nmod_mat(l,1,[x[k+i+l] for i in range(l)],2)
    try: q=[int(c) for c in A.solve(b).entries()]+[1]
    except Exception: ct['singular']+=1; continue
    ys=range(m0-l,m0+g)
    if not all(sum(q[s]*x[y+s] for s in range(l+1))%2==0 for y in ys): ct['recfail']+=1; continue
    Q=nmod_poly(q,2); fac=Q.factor()[1]
    e1=dict((str(f),e) for f,e in fac).get('x + 1',0)
    typ='(x+1)^l' if e1==l else ('(x+1)^%s·rest'%('+' if e1 else '0'))
    ct[typ]+=1
    c=[sum(q[s]*a[y+s] for s in range(l+1))//2 for y in ys]
    beta=''.join(str(sum(q[s]*c[i+s] for s in range(l+1))%2) for i in range(len(c)-l))
    bz[(typ,beta.count('1')==0)]+=1
    if typ!='(x+1)^l' and len(ex)<8: ex.append((n0,m0,g,[(str(f),e) for f,e in fac],beta))
print(ct); print('beta all-zero by type:',bz)
for e in ex: print(e)
