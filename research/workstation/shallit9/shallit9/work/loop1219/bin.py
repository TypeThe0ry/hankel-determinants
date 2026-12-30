import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
import itertools
from collections import Counter
a=seq(6000); P=2305843009213693951
cods=[c for c in itertools.product((0,1),repeat=4) if 0<sum(c)<4]
zero=Counter(); none4=[]; lastzero={}
tot=0
for n in range(1,49):
    seen=set()
    for k in range(24*n+64):
        w=tuple(a[k:k+2*n-1])
        if w in seen: continue
        seen.add(w); tot+=1
        nz=[]
        for c in cods:
            d=nmod_mat(n,n,[c[w[i+j]-1] for i in range(n) for j in range(n)],P).det()
            if d==0: zero[c]+=1; lastzero[c]=n
            else: nz.append(c)
        if not any(sum(c)==1 for c in nz): none4.append((n,k,len(nz)))
print('windows',tot)
for c in cods: print(c,'zero windows',zero[c],'largest n with a zero',lastzero.get(c))
print('windows where all four indicators vanish:',len(none4),none4[:10], 'max n',max([x[0] for x in none4],default=None))
print('windows where ALL 14 binary codings vanish:',[x for x in none4 if x[2]==0][:10])
