from lib import *
import sys
n=int(sys.argv[1]); e=int(sys.argv[2]); k=int(sys.argv[3]); S=int(sys.argv[4]) if len(sys.argv)>4 else 2
# pool: det(type, m, shift)
types=['p','f','g','s']  # psi, psi.f, psi.g, psi.(f+g)
def W(psi,t):
    if t=='p': return psi
    if t=='f': return comp(psi,F)
    if t=='g': return comp(psi,G)
    return tuple((a+b)%P for a,b in zip(comp(psi,F),comp(psi,G)))
shifts=range(k-S,k+S+2)
orders=[n-1,n,n+1]
feat=[(t,m,s) for t in types for m in orders for s in shifts]
prods=[(a,b) for i,a in enumerate(feat) for b in feat[i:] if a[1]+b[1]==2*n]
print(len(feat),len(prods))
rows=[]
N=len(prods)+30
for _ in range(N):
    psi=rnd(); Ws={t:W(psi,t) for t in types}
    d={a:H(Ws[a[0]],a[1],a[2]) for a in feat}
    T=H(psi,2*n,2*k+e)
    rows.append([T]+[d[a]*d[b]%P for a,b in prods])
ns=nullspace(rows,len(prods)+1)
print("nullity",len(ns))
for v in ns:
    if v[0]: print("T involved", [(prods[i-1],ratrec(c)) for i,c in enumerate(v) if i and c][:20])
print("T-involving:",sum(1 for v in ns if v[0]))
