import math
from fractions import Fraction
exec(open('gapopt.py').read().split('for allowed,name')[0].replace("int(sys.argv[1]) if len(sys.argv)>1 else 131072","131072"))
def best(n):
    bb=None
    for b,e in certs:
        L=(e+1)*(e+2)//2; r=e*(e+1)//2
        for ls in range(0,62):
            s=1<<ls
            if s<e: continue
            A=(L-1)*(e-1)+2*e*(s-1); G=L*(e-1)+2*e*(s-1)
            U=-(-A//s); H=1-(-G//s); Hp=H-(e-1); over=max(Hp+U+1,e)
            B=b*s; Q=n//B
            if Q-U-1>base or Q-over<=0: continue
            rk=r*s*(Q-over)
            if bb is None or rk>bb[0]: bb=(rk,b,e,s)
    return bb
worst=None
for n in range(131073,1<<19):
    rk=best(n)[0]; k=Fraction(2*n,rk)-1
    if worst is None or k>worst[0]: worst=(k,n,best(n))
print(worst, float(worst[0]))
