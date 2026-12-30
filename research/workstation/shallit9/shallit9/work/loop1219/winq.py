import sys; sys.path.insert(0,'.')
from h import *
import pickle, collections
from flint import nmod_poly
a=seq(1<<15); x=[c&1 for c in a]
(wins,)=pickle.load(open('win.pkl','rb'))
def minpoly(bits,upto):
    C=1;B=1;L=0;m=1;Sv=0
    for n,b in enumerate(bits[:upto]):
        Sv=(Sv<<1)|b
        d=bin(C & Sv).count('1')&1
        if d==0: m+=1
        elif 2*L<=n:
            T=C; C^=B<<m; L=n+1-L; B=T; m=1
        else:
            C^=B<<m; m+=1
    return C,L
def desc(C,L):
    # connection poly C(z)=1+c1 z+...; characteristic poly = reversed, degree L
    co=[(C>>i)&1 for i in range(L+1)]
    P=nmod_poly(co[::-1],2)
    c,fac=P.factor()
    out=[]
    for f,e in fac:
        d=f.degree()
        # order of root: smallest N with f | z^N-1 (if f != z)
        if f==nmod_poly([0,1],2): out.append(('z',e)); continue
        N=1
        zN=nmod_poly([0,1],2)
        t=zN % f
        cur=t
        while cur!=nmod_poly([1],2) % f:
            cur=(cur*t)%f; N+=1
            if N>5000: N=None;break
        out.append((d,N,e))
    return out
types=collections.Counter(); ex={}
for n,m,g,ok in wins:
    if g<6 or n>60: continue
    k=m-n+1; l=n-1
    C,L=minpoly(x[k:k+2*l+g+5], 2*l+g)   # recurrence valid on l+l'-1 = 2l+g terms
    if L!=l: continue
    d=tuple(sorted(desc(C,L),key=str))
    key=(n,g,d)
    types[key]+=1; ex.setdefault(key,k)
print('distinct (n_top, side, factor-type) for side>=6, n_top<=60:',len(types))
for key,cnt in sorted(types.items()):
    print(key[0],key[1],'count',cnt,'k_ex',ex[key],'factors (deg, order, mult):',key[2])
