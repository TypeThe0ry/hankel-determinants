import sys, itertools, math
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
from flint import nmod_mat
P=(1<<61)-1
a=seq(1200)
NMAX,KMAX=20,200
def first_zero(v):
    b=[v[c-1] for c in a]
    for n in range(1,NMAX+1):
        for k in range(KMAX):
            if nmod_mat(n,n,[b[k+i+j]%P for i in range(n) for j in range(n)],P).det()==0:
                return (n,k)
    return None
res=[]
for v in itertools.product(range(-3,7),repeat=4):
    if len(set(v))<4 and False: pass
    if math.gcd(*v)!=1: continue
    # normalise sign: first nonzero positive
    nz=[x for x in v if x]
    if not nz or nz[0]<0: continue
    res.append((v,first_zero(v)))
surv=[v for v,z in res if z is None]
import pickle; pickle.dump(res,open("survey.pkl","wb"))
print('points',len(res),'survivors (no zero n<=%d,k<%d):'%(NMAX,KMAX),len(surv))
print('survivors:',surv[:60])
print('1234',[z for v,z in res if v==(1,2,3,4)],'3456',[z for v,z in res if v==(3,4,5,6)])
