import json,glob
from collections import Counter
R=[]
for f in glob.glob('survey_*.json'): R+=json.load(open(f))
def inG(m,l): return 3**(l-1)+2<=m%3**l<=3**l-3**(l-1)-1
def cz(n,k): return any(inG(n,l) and inG(n+k,l) for l in range(1,14))
def v3(n):
    a=0
    while n and n%3==0: n//=3;a+=1
    return a,n
C=Counter(); bad=[]
for r in R:
    m,q=r['m'],r['q']; j=m-1
    a,m0=v3(m); b,q0=v3(q) if q else (99,0)
    hat = q>0 and a==b and m0%3==2 and q0%3==2
    for mu,x in ((2,1),(1,2)):
        if not r['n%d'%mu]: continue
        if mu==2 and cz(3*q+1,3*j+1) and cz(3*q+2,3*j+1): continue
        if mu==1 and cz(3*q+1,3*j+2): continue
        v=r['P%d'%mu]
        if isinstance(v,list):  # Phi=0: need P!=0
            C['Phi=0', 'P!=0' if v[1] else 'P=0']+=1
            if not v[1]: bad.append((m,q,mu,'Phi0P0'))
            continue
        if 'r1' not in r: C['boundary(Phi!=0)', v>0]+=1; continue
        rp=r['r1']-1
        if hat: C['hat closed form', v>0]+=1
        elif rp>=0: C['convex lemma', v>0]+=1
        else:
            M = (r['bp']>=-1e-12) == (rp>-1)
            C['nonconvex: fact M', M, v>0]+=1
            if not M: bad.append((m,q,mu,'noM'))
for k,v in sorted(C.items(),key=str): print(k,v)
print('total',sum(C.values()),'bad',bad[:10])
