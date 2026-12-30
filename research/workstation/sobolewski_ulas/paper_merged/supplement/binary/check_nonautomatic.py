# Problem 6.1 at t=-1 (z=-1/2, not a root of unity => all u_k != 0 => H(n,-1)=0 iff R_n(-1/2)=0).
# N=n-1 with runs (from the bottom) 2^a, 1, 2^b, top run of ones.  Claim: zero iff b=a+1.
from fractions import Fraction as F
from roots import rk
def R(n,z):
    return sum(F(2)**(k-1)*z**k/(z**r-1) for k,r in enumerate(rk(n)))
def build(a,b):
    runs=[2]*a+[1]+[2]*b; nr=len(runs); bits=[]
    for i,L in enumerate(runs):
        bits += [1 if (nr-1-i)%2==0 else 0]*L
    return sum(v<<i for i,v in enumerate(bits))
if __name__=='__main__':
    bad=[]
    for a in range(0,13):
        row=''
        for b in range(1,15):
            z=(R(build(a,b)+1,F(-1,2))==0); row+='0' if z else '.'
            if z!=(b==a+1): bad.append((a,b))
        print('%2d'%a,row)
    print('exceptions to (zero iff b=a+1):',bad)
    from su import hg
    for a,b in [(0,1),(1,2),(2,3),(1,1),(2,2),(1,3),(0,2)]:
        n=build(a,b)+1; h,_=hg(n,0); print((a,b),'n=',n,'H(n,-1)==0 via recursion polynomial:',h(-1)==0)
