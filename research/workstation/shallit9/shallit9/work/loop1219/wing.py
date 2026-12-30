import sys; sys.path.insert(0,'.')
from h import *
import pickle, collections, random
from flint import nmod_mat
from multiprocessing import Pool
a=seq(1<<15)
(wins,)=pickle.load(open('win.pkl','rb'))
def v2(x):
    x=abs(int(x)); c=0
    if x==0: return 99
    while x%2==0: x//=2; c+=1
    return c
def work(w):
    n0,m0,g,ok=w; out=[]
    for n in range(n0,n0+g):
        for m in range(m0,m0+g):
            k=m-n+1
            d=min(n-n0+1,n0+g-n,m-m0+1,m0+g-m)
            nul=n-nmod_mat(n,n,[a[k+i+j]&1 for i in range(n) for j in range(n)],2).rank()
            H,S=HS(a,n,k)
            out.append((g,d,nul,v2(H),v2(S)))
    return out
if __name__=='__main__':
    random.seed(1)
    cand=[w for w in wins if w[2]>=4 and w[0]+w[2]<=70 and w[3]]
    sq=[w for w in cand if w[0]+w[2]//2 in (16,32,64) ]  # crude: exclude windows centred on n=p row
    cand=[w for w in cand if w not in sq]
    sm=random.sample(cand,600)
    res=[x for r in Pool(44).map(work,sm,chunksize=4) for x in r]
    print('cells',len(res),'nullity==depth for all:',all(r[1]==r[2] for r in res))
    print('v2(H)>=depth all:',all(r[3]>=r[1] for r in res),' v2(S)>=depth-1 all:',all(r[4]>=r[1]-1 for r in res))
    ex=collections.defaultdict(collections.Counter); dl=collections.defaultdict(collections.Counter)
    for g,d,nul,vh,vs in res:
        ex[d][min(vh-d,6)]+=1; dl[d][max(-4,min(vs-vh,4))]+=1
    for d in sorted(ex):
        tot=sum(ex[d].values())
        print('depth',d,'cells',tot,'P[v2(H)-depth = 0,1,2,..,>=6]:',[round(ex[d][i]/tot,3) for i in range(7)])
    for d in sorted(dl):
        tot=sum(dl[d].values())
        print('depth',d,'P[v2(S)-v2(H) = <=-4..>=4]:',[round(dl[d][i]/tot,3) for i in range(-4,5)])
    # doubling test
    W=collections.defaultdict(list)
    for n,m,g,ok in wins: W[(n,g)].append(m)
    S=set((n,m,g) for n,m,g,ok in wins)
    hit=0;tot=0;offs=collections.Counter()
    for n,m,g,ok in wins:
        if g<6 or n>30 or m>4000: continue
        tot+=1; f=False
        for dn in range(-3,4):
            for dm in range(-4,5):
                for dg in (-2,0,2):
                    if (2*n+dn,2*m+dm,2*g+dg) in S: f=True; offs[(dn,dm,dg)]+=1
        hit+=f
    print('doubling test: windows side>=6,n<=30:',tot,'with a window near (2n,2m,2g):',hit,offs.most_common(5))
