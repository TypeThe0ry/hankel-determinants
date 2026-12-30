import sys,pickle
b=int(sys.argv[1]); p=int(sys.argv[2])
sys.argv=['x',str(b),str(p)]
src=open('modauto.py').read().split("# BFS over")[0]
exec(src)
HS_,INFO,DS_=pickle.load(open(f'ex{b}.pkl','rb'))
from fractions import Fraction as F
def red(pair):
    x,y=pair
    if y==0: return (1,0) if x!=0 else (0,0)
    x=F(x)
    if x.denominator%p==0: return (1,0)
    return (x.numerator*pow(x.denominator,-1,p)%p,1)
# compare state components with reductions where reduction is well-defined (exact pairs normalized differently, so compare only zero-ness of det comp)
bad=0;tot=0
for m in range(1,4000):
    ds=[int(ch) for ch in __import__('numpy').base_repr(m,b)]
    st=state_of(ds[0],p)
    for e in ds[1:]: st=child(st,e,p)
    z=st[4][0]==0; tz=HS_[m+1][0]==0
    tot+=1
    if tz and not z: bad+=1; print('INCONSISTENT',m)
    # also direct det mod p
print('checked',tot,'bad',bad)
