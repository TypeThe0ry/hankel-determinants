import itertools, pickle
from flint import nmod_mat
P=(1<<61)-1
def fixed(m,N):
    w=[1]
    while len(w)<N:
        w=[c for x in w for c in m[x]]
    return w[:N]
NMAX,KMAX=16,120
res=[]
for imgs in itertools.product(itertools.product((1,2,3,4),repeat=2),repeat=4):
    if imgs[0][0]!=1: continue
    m={i+1:imgs[i] for i in range(4)}
    w=fixed(m,2*NMAX+KMAX+5)
    if len(set(w))<4: continue
    ok=True
    for n in range(1,NMAX+1):
        for k in range(KMAX):
            if nmod_mat(n,n,[w[k+i+j] for i in range(n) for j in range(n)],P).det()==0: ok=False; break
        if not ok: break
    res.append((imgs,ok,n))
pickle.dump(res,open('morph.pkl','wb'))
surv=[r[0] for r in res if r[1]]
print('morphisms with all 4 letters',len(res),'zero-free n<=16,k<120:',len(surv))
for s in surv[:40]: print(s)
