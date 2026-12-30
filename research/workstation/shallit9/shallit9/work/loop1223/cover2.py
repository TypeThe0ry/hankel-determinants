import sys; sys.path.insert(0,'../loop1219')
from h import seq
a=bytes(seq(1<<17))
worst=0
for n in list(range(6,140))+[257,258,259,513,514,515]:
    L=2*n-1; seen=set(); last=0
    for k in range(len(a)-L):
        f=a[k:k+L]
        if f not in seen: seen.add(f); last=k
        if len(seen)==14*n-14: break
    r=last/(96*n-145); worst=max(worst,r)
    if r>0.9: print(n,last,96*n-145)
print('max ratio firstocc/scan',worst)
