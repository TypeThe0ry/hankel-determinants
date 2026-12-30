import sys; sys.path.insert(0,'../loop1219')
from h import seq
a=seq(1<<16)
pairs={}
for i in range(len(a)-1):
    p=(a[i],a[i+1]); pairs.setdefault(p,i)
print(sorted(pairs.items(),key=lambda x:x[1]))
qmax=max(pairs.values())
# claim: every factor of length L=2n-1 (n>=6) occurs at k <= 2^m*(qmax+2)-L where 2^m = least power of 2 >= L-1
import math
bad=[]
for n in range(6,200000):
    L=2*n-1; m=math.ceil(math.log2(L-1)); bound=(1<<m)*(qmax+2)-L
    if bound>96*n-145: bad.append(n)
print('qmax',qmax,'orders where proven bound exceeds scanned range:',len(bad),bad[:10])
# direct check small n: first occurrences of all length-L factors
for n in [6,7,8,9,17,33,100,300]:
    L=2*n-1; seen={}
    for k in range(len(a)-L):
        f=bytes(a[k:k+L])
        if f not in seen: seen[f]=k
    print(n,'factors',len(seen),'=14n-14?',len(seen)==14*n-14,'max first occ',max(seen.values()),'scan bound',96*n-145)
