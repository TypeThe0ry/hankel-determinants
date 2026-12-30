import sys; sys.path.insert(0,'../loop1219')
from h import seq, hank
from collections import Counter
a=seq(1<<14)
res=Counter()
for n in range(2,41):
    for k in range(0,4000):
        d=hank(a,n,k).det()
        s=1 if d>0 else -1
        res[(n%4,k%4,s)]+=1
for nm in range(4):
  for km in range(4):
    print(nm,km,res[(nm,km,1)],res[(nm,km,-1)])
