from lib import *
import sys
n=int(sys.argv[1]); e=int(sys.argv[2]); lo=int(sys.argv[3]); hi=int(sys.argv[4]); types=sys.argv[5]  # e.g. pfgs
Ks=int(sys.argv[6]) if len(sys.argv)>6 else 1   # k class modulus (k%Ks==0 ...)
def W(psi,t):
    if t=='p': return psi
    if t=='f': return comp(psi,F)
    if t=='g': return comp(psi,G)
    return tuple((a+b)%P for a,b in zip(comp(psi,F),comp(psi,G)))
offs=range(lo,hi+1)
orders=[n-1,n,n+1]
feat=[(t,m,s) for t in types for m in orders for s in offs]
prods=[(a,b) for i,a in enumerate(feat) for b in feat[i:] if a[1]+b[1]==2*n]
print(len(feat),len(prods),flush=True)
rows=[]
N=len(prods)+60
random.seed(1)
for _ in range(N):
    psi=rnd(); k=random.randrange(8,3000); k-=k%Ks
    Ws={t:W(psi,t) for t in types}
    d={a:H(Ws[a[0]],a[1],a[2]+k) for a in feat}
    T=H(psi,2*n,2*k+e)
    rows.append([T]+[d[a]*d[b]%P for a,b in prods])
ns=nullspace(rows,len(prods)+1)
print("nullity",len(ns),"T-involving",sum(1 for v in ns if v[0]))
for v in ns:
    if v[0]:
        print([(prods[i-1],ratrec(c)) for i,c in enumerate(v) if i and c][:12]);break
