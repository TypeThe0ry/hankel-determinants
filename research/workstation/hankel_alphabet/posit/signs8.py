# sign patterns of exact Hankel dets by (shift mod 4, order mod 4), i<64, n<=16
import sys, collections
sys.path.insert(0,'src')
from dbl_eval import det
L=300
lam=[0]*(L+4)
for k in range(L+4): lam[k]=(1 if (k//2)%2==0 else -1) if k%2==0 else lam[(k-1)//2]
b=[(lam[j+1]+lam[j+2])//2 for j in range(L)]
c=[0]*L
for j in range(L//2): c[2*j]=(-1)**j; c[2*j+1]=(-1)**j*b[j]
C={}
C['c+2']=[x+2 for x in c]; C['c+3']=[x+3 for x in c]
for t in (2,3,-2,-3): C['b%+d'%t]=[x+t for x in b]
C['4+c_j+c_j1']=[4+c[j]+c[j+1] for j in range(L-1)]
C['4+c_j-c_j1']=[4+c[j]-c[j+1] for j in range(L-1)]
C['2c_j+c_j1']=[2*c[j]+c[j+1] for j in range(L-1)]
# 4-value doubling survivors (first three distinct morphisms from dbl output)
seqs={}
for l in open('dbl/seqs.txt'):
    n,k,s=l.split(); seqs[n]=s
used=set()
for l in open('dbl/out_k2l4_k3l3.txt'):
    if not l.startswith('F2PASS'): continue
    w=l.split(); name=w[2]
    cod=list(map(int,w[4].split('=')[1].split(','))); kap=int(w[5].split('=')[1])
    f=[cod[int(ch)] for ch in seqs[name][:L]]; e=[]
    for j,x in enumerate(f): sg=-1 if j&1 else 1; e+=[sg*kap,sg*x]
    if len(set(e))!=4 or name in used: continue
    used.add(name); C['dbl:%s:%s:k%d'%(name,','.join(map(str,cod)),kap)]=e[:L]
    if len(used)>=1: break
for nm,a in C.items():
    tab=collections.defaultdict(collections.Counter); zeros=0
    for i in range(128):
        for n in range(1,17):
            d=det([[a[i+r+t] for t in range(n)] for r in range(n)])
            if d==0: zeros+=1
            tab[(i%8,n%8)][(d>0)-(d<0)]+=1
    const=[k for k,v in sorted(tab.items()) if len(v)==1]
    print('%-40s values=%d zeros=%d  constant-sign classes (i%%8,n%%8): %s'%(nm,len(set(a)),zeros,' '.join('%s%s'%(k,'+' if list(tab[k])[0]>0 else '-') for k in const)),flush=True)
