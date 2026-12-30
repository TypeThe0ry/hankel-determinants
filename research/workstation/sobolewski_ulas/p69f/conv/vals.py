import pickle,sys
from collections import Counter
b=int(sys.argv[1]); HS,INFO,DS=pickle.load(open(f'ex{b}.pkl','rb'))
def v(x,p):
    n,d=x.numerator,x.denominator;k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
for p in [int(x) for x in sys.argv[2:]]:
    C=Counter(); Cx=Counter()
    for n,(h,s) in HS.items():
        if s!=0 and h!=0: C[v(h,p)]+=1
    for q,(x,y) in DS.items():
        if y!=0 and x!=0: Cx[v(x,p)]+=1
    print(p,'theta vals',sorted(C.items())[-6:],' x vals',sorted(Cx.items())[:3],sorted(Cx.items())[-4:])
