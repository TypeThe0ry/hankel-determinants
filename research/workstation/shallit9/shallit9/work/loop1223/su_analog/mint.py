import sys
sys.path.insert(0,'/data/projects/math/shallit9/shallit9/work/loop1219')
from h import seq, HS
from fractions import Fraction
a=seq(6000)
for n in range(10,81,10):
    vals=[]
    for k in range(0,500):
        H,S=HS(a,n,k); H,S=int(H),int(S)
        if S: vals.append((abs(Fraction(-H,S)),k,float(Fraction(-H,S))))
    vals.sort()
    pos=sum(1 for v in vals if v[2]>0)
    print(n,'min|t|',['%.4g@%d'%(float(v[0]),v[1]) for v in vals[:3]],'positive',pos,flush=True)
