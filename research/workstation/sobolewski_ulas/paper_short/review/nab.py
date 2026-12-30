from fractions import Fraction as F
from common import *
gam=lambda r: 1/(F(-1,2)**r-1)
def S(N):
    r=runpos(N); return sum((-1)**k*gam(r[k]) for k in range(len(r)))
def Nab(a,b):
    # runs from LSB: a twos, one 1, b twos; top run ones -> build MSB-first
    lens=[2]*b+[1]+[2]*a   # MSB first
    s='';c='1'
    for L in lens: s+=c*L; c='0' if c=='1' else '1'
    return int(s,2), s
print("N(0,1)",Nab(0,1),"N(1,2)",Nab(1,2), "54=",bin(54))
bad=0
for a in range(0,15):
    for b in range(0,16):
        N,s=Nab(a,b)
        if S(N)!=F(-2,3)*(a+1-b): bad+=1
        if (S(N)==0)!=(b==a+1): bad+=1
print("bad",bad)
