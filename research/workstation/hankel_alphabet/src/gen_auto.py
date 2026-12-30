# letter sequences: fixed points of uniform morphisms (k=2: <=4 letters; k=3: <=3 letters [4 letters optional]),
# plus driver windows (PF, RS, PD, TM) of length 1..2. Dedupe by first-occurrence relabelling of a long prefix.
import itertools, sys
LF=6100; PRE=600
def fixed(m,k):
    s=[0]
    while len(s)<LF:
        s=[c for x in s for c in m[x]]
    return s[:LF]
def canon(s):
    d={}; return tuple(d.setdefault(x,len(d)) for x in s)
seen={}; 
def add(s,name):
    c=canon(s)
    if len(set(c))<2: return
    key=c[:PRE]
    if key in seen: return
    seen[key]=(name,c)
k4=len(sys.argv)>1 and sys.argv[1]=='k3l4'
for k,L in [(2,2),(2,3),(2,4),(3,2),(3,3)]+([(3,4)] if k4 else []):
    imgs=list(itertools.product(range(L),repeat=k))
    for m in itertools.product(imgs,repeat=L):
        if m[0][0]!=0 or m[0]==(0,)*k: continue
        s=fixed(m,k)
        if len(set(s[:PRE]))<L: continue   # use all letters
        add(s,'k%d_%s'%(k,'|'.join(''.join(map(str,x)) for x in m)))
# drivers
N=LF+4
lam=[0]*N
for j in range(N): lam[j]=(1 if (j//2)%2==0 else -1) if j%2==0 else lam[(j-1)//2]
rs=[1]*N
for n in range(1,N): rs[n]= rs[n//2] if n%2==0 else ((-1)**(n//2))*rs[n//2]
tm=[bin(n).count('1')%2 for n in range(N)]
pd=[]
for n in range(N):
    m=n+1; v=0
    while m%2==0: m//=2; v+=1
    pd.append(v%2)
for nm,d in [('PF',lam),('RS',rs),('TM',tm),('PD',pd)]:
    for w in (1,2):
        for off in (0,1):
            add([tuple(d[j+off:j+off+w]) for j in range(LF)],'%s_w%d_o%d'%(nm,w,off))
with open('dbl/seqs.txt','w') as f:
    for key,(name,c) in seen.items():
        f.write('%s %d %s\n'%(name,len(set(c)),''.join(map(str,c))))
import collections
print(len(seen),'distinct letter sequences', collections.Counter(len(set(c)) for n,c in seen.values()))
