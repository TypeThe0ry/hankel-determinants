import sys; sys.path.insert(0,'.')
from h import seq
from flint import nmod_mat
a=seq(1<<14); x=[c&1 for c in a]
def odd(n,k): return nmod_mat(n,n,[x[k+i+j] for i in range(n) for j in range(n)],2).rank()==n
def sig(w):
    m={1:[1,2],2:[2,3],3:[1,4],4:[3,2]}; return [c for y in w for c in m[y]]
VJ={4:1,5:3,6:5,7:9}
tot=bad=0
for j,v in VJ.items():
    p=1<<j
    qs=[q for q in range(1,len(a)//p-4) if a[q]==2 and a[q+1]==2][:6]
    for q in qs:
        w2=[2]; wx=[a[q-1]]
        for _ in range(j): w2=sig(w2); wx=sig(wx)
        d=0
        while (wx[-1-d]-w2[-1-d])%2==0: d+=1
        for t in range(-(2*v+2*d+1),2*v+2):
            k=q*p+t
            if t>=-d: orders=[p-v,p+v+1-t]
            else: orders=[]
            if t<=-d: orders+= [p-v-d-t,p+v+d+1]
            for n in orders:
                tot+=1
                if not odd(n,k): bad+=1; print('FAIL',j,q,t,n)
            # between the two certified orders all even?
print('frame cells checked',tot,'failures',bad)
