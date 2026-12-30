import sys
from fractions import Fraction as Fr
exec(open('padic41.py').read().split("def v(")[0].replace("N=int(sys.argv[1])","N=%s"%sys.argv[1]))
def v(x,p):
    a,b=x.numerator,x.denominator; k=0
    while a%p==0: a//=p;k+=1
    while b%p==0: b//=p;k-=1
    return k
P=[2,3,5,7,11,13]
bad={}
for n in range(2,N+1):
    s=tuple(p for p in P if v(th[n],p)<0)
    bad[n]=s
for k in range(1,len(P)+1):
    S=P[:k]; L=[n for n in bad if not any(p in bad[n] for p in S)]
    print(S,len(L),L[:20])
# also how often v_p(theta_n) <0 
