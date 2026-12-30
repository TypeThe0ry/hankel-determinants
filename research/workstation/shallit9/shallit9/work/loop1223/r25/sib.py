import pickle
from flint import nmod_mat
res=pickle.load(open('morph.pkl','rb'))
surv=[r[0] for r in res if r[1]]
def fixed(m,N):
    w=[1]
    while len(w)<N: w=[c for x in w for c in m[x]]
    return w[:N]
def canon(w):
    mp={};o=[]
    for c in w:
        if c not in mp: mp[c]=len(mp)
        o.append(mp[c])
    return tuple(o)
def firstzero(w,P,NMAX,KMAX):
    for n in range(1,NMAX+1):
        for k in range(KMAX):
            if nmod_mat(n,n,[w[k+i+j] for i in range(n) for j in range(n)],P).det()==0: return (n,k)
    return None
seen=set()
primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47]
for s in surv:
    m={i+1:s[i] for i in range(4)}
    w=fixed(m,1500); c=canon(w[:400])
    if c in seen: continue
    seen.add(c)
    if firstzero(w,(1<<61)-1,40,400): continue
    out=[]
    for p in primes:
        z=firstzero(w,p,40,400)
        out.append((p,z))
    good=[p for p,z in out if z is None]
    print(s,'zero-free primes (n<=40,k<400):',good,' worst-surviving:',max(out,key=lambda x:(x[1] is None, x[1] or (0,0))),flush=True)
