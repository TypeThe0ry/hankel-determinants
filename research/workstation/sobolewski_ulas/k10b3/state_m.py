exec(open('inv_m.py').read().split("QMAX=")[0])
from collections import defaultdict
QMAX=82
rng=defaultdict(lambda: defaultdict(lambda:[9e9,-9e9]))
def upd(key,name,v):
    v=float(v); a=rng[key][name]; a[0]=min(a[0],v); a[1]=max(a[1],v)
for m in range(1,11):
    Wn='W%d'%(m-1); Hn='H%d'%m
    for q in range(1,QMAX):
        h,T=DS(Hn,q); d,S=DS(Wn,q); e,eS=DS(Wn,q+1); G=bord(Wn,q); hA,TA=DS(Hn,q+1); gm=bord(Hn,q)
        if not(d and T and e and TA): continue
        delta=q_(e,d); Dl=q_(eS,e)-q_(S,d); r=q_(TA,c*delta*T); beta=q_(h,T)-q_(hA,TA); wv=q_(G,d)*q_(gm,T)
        key=(m,q%3)
        upd(key,'th',q_(h,T)); upd(key,'r',r); upd(key,'beta*sgn(d)',beta*(1 if delta>0 else -1)); upd(key,'Dl',Dl)
        upd(key,'w',wv); upd(key,'sgn d',1 if delta>0 else -1); upd(key,'sig',q_(S,d))
for k in sorted(rng):
    print(k, '  '.join('%s[%.3g,%.3g]'%(n,a[0],a[1]) for n,a in rng[k].items()))
