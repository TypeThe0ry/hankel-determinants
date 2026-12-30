import sys; sys.path.insert(0,'../loop1219')
from h import seq, hank
a=seq(1<<15)
for n in [8,16,24,32,48,64]:
    L=2*n-1; seen={}
    for k in range(0,20000):
        f=bytes(a[k:k+L])
        if (f,k%2) not in seen: seen[(f,k%2)]=k
    ev=[0,0];od=[0,0]
    for (f,par),k in seen.items():
        d=hank(a,n,k).det(); s=(1 if d>0 else -1)*(-1)**(n//2)
        (ev if par==0 else od)[0 if s>0 else 1]+=1
    print(n,'k even: match',ev[0],'anti',ev[1],' k odd: match',od[0],'anti',od[1],flush=True)
