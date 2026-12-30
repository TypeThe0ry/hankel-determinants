import sys; sys.path.insert(0,'../loop1219')
from h import seq, hank
from flint import nmod_mat
from collections import Counter
a=seq(1<<14)
def v2(x):
    x=abs(int(x)); return 99 if x==0 else (x&-x).bit_length()-1
C=Counter()
for n in range(6,41):
    L=2*n-1; seen=set()
    for k in range(0,6000):
        f=bytes(a[k:k+L])
        if f in seen: continue
        seen.add(f)
        M=[[a[k+i+j] for j in range(n)] for i in range(n)]
        m2=nmod_mat(M,2); d=n-m2.rank()
        if d==0: continue
        m2J=nmod_mat([[x+1 for x in r] for r in M],2); q1zero=(n-m2J.rank()==d)
        H=int(hank(a,n,k).det()); H2=int(nmod_mat and __import__('flint').fmpz_mat(n,n,[a[k+i+j]+2 for i in range(n) for j in range(n)]).det())
        S=(H2-H)//2
        va,vb,vs=v2(H),v2(H2),v2(S)
        key=('Q1=0' if q1zero else 'Q1=1', 'lvl2ok' if va==d else 'deep')
        C[key+('a<a2' if va<vb else 'a>a2' if va>vb else 'eq',)]+=1
        if q1zero: C[('Q1=0','vS-d',min(vs-d,5))]+=1
for k,v in sorted(C.items(),key=str): print(k,v)
