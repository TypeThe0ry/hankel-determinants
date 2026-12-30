import sys; sys.path.insert(0,'.')
from h import *
import pickle, collections
from flint import nmod_mat, nmod_poly
a=seq(1<<15); x=[c&1 for c in a]
(wins,)=pickle.load(open('win.pkl','rb'))
ct=collections.Counter(); ex=[]
for n0,m0,g,_ in wins:
    l=n0-1
    if l<1 or l>50: continue
    k=m0-l
    if k<0: continue
    A=nmod_mat(l,l,[x[k+i+s] for i in range(l) for s in range(l)],2); b=nmod_mat(l,1,[x[k+i+l] for i in range(l)],2)
    try: q=[int(c) for c in A.solve(b).entries()]+[1]
    except Exception: ct['singular']+=1; continue
    Q=nmod_poly(q,2)
    sq=all(q[i]==0 for i in range(1,l+1,2))
    gg=min(g,6)
    ct[(gg,'Q(1)=%d'%(sum(q)%2))]+=1; ct[(gg,'square' if sq else 'nonsq')]+=1
    if sum(q)%2==1 and len(ex)<6: ex.append((n0,m0,g,str(Q)))
for k in sorted(ct,key=str): print(k,ct[k])
print(ex)
