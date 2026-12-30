import sys; sys.path.insert(0,'../loop1219')
from h import seq, hank
from collections import Counter
a=seq(4096)
def v2(x):
    x=abs(int(x)); return (x&-x).bit_length()-1
vs=[]
for n in range(1,301):
    vs.append(v2(hank(a,n,0).det()))
print(vs)
print(Counter(vs))
