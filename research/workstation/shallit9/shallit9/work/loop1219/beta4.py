import sys; sys.path.insert(0,'.')
from h import *
import pickle, collections
from flint import nmod_mat
a=seq(1<<15); x=[c&1 for c in a]
(wins,)=pickle.load(open('win.pkl','rb'))
ct=collections.Counter(); gs=collections.Counter(w[2] for w in wins)
print('window side lengths g (all 65622):',sorted(gs.items())[:14],'odd g>=3:',sum(c for g,c in gs.items() if g%2 and g>=3))
for n0,m0,g,_ in wins:
    l=n0-1
    if g!=1 or l<1 or l>50 or m0-l<0: continue
    k=m0-l
    A=nmod_mat(l,l,[x[k+i+s] for i in range(l) for s in range(l)],2); b=nmod_mat(l,1,[x[k+i+l] for i in range(l)],2)
    q=[int(c) for c in A.solve(b).entries()]+[1]
    beta=(sum(q[s]*q[t]*a[k+s+t] for s in range(l+1) for t in range(l+1))//2)%2
    ct[beta]+=1
print('g=1 windows: beta value counts (1 => v2(H)=1 exactly):',dict(ct))
