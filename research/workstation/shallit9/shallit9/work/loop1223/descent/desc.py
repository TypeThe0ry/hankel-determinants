import sys, pickle
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq
from flint import nmod_mat
P=(1<<61)-1
a=seq(3000)
res=pickle.load(open('../free4/survey.pkl','rb'))
fail=[v for v,z in res if z is not None and len(set(v))==4 and z[0]>=6][:12]
fail=[(3,4,5,6)]+fail
NM,KM=28,500
for v in fail:
    b=[v[c-1] for c in a]
    Z=set()
    for n in range(1,NM+1):
        for k in range(KM):
            if nmod_mat(n,n,[b[k+i+j]%P for i in range(n) for j in range(n)],P).det()==0: Z.add((n,k))
    big=[(n,k) for n,k in Z if n>=8 and k<KM//2]
    nodesc=[(n,k) for n,k in big if not any((m,l) in Z for m in range(n//2-1,(n+1)//2+2) for l in range(k//2-2,k//2+3))]
    byn={}
    for n,k in Z: byn[n]=byn.get(n,0)+1
    print(v,'zeros',len(Z),'per n',[byn.get(n,0) for n in range(1,NM+1)],'| n>=8:',len(big),'without half-size parent zero:',len(nodesc),sorted(nodesc)[:5],flush=True)
