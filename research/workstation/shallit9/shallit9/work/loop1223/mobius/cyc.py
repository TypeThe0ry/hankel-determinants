import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from math import gcd, prod
a=seq(6000)
M=prod((2**m-1)*(2**m+1) for m in range(1,121))
for n in (16,20,24,32,40):
    tot=hit=0; ex=None
    for k in range(0,40*n):
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S==0: continue
        d=abs(S)//gcd(H,S)
        if d==1: continue
        tot+=1
        # strip 2s and 3s (too common) then test cyclotomic-type primes
        dd=d
        for p in (2,3): 
            while dd%p==0: dd//=p
        if dd>1 and gcd(dd,M)>1: hit+=1
        elif ex is None: ex=(k,d)
    print(n,tot,'den has a prime>3 dividing some 2^m+-1 (m<=120):',hit,'ex without',ex,flush=True)
