import sys; sys.path.insert(0,'.')
from h import *
from flint import fmpz_poly
a=seq(1<<12)
INF=10**9
def v2(x):
    x=abs(int(x)); c=0
    if x==0: return INF
    while x%2==0: x//=2; c+=1
    return c
st=None
for i in range(1,8):
    J=i+3; p=2**J; w=a[p:2*p]
    Phi=fmpz_poly([1]+[0]*(2**(i-1)-1)+[1])
    A=fmpz_poly([int(c==2) for c in w]); B=fmpz_poly([int(c==3) for c in w]); C=fmpz_poly([int(c==4) for c in w]); U=fmpz_poly(w)
    val=lambda P: v2(P.resultant(Phi))
    obs=(val(A),val(B),val(A+C),val(U))
    pred=None
    if st:
        a_,b_,g_=st; pred=(min(1+2*a_,2*b_),min(2*g_,1+2*a_),1+2*a_,1+2*a_)
    f=lambda t: tuple('inf' if x>=INF else x for x in t) if t else None
    print('level i=%d J=%d'%(i,J),'observed (a,b,gamma,nu)=',f(obs),'predicted',f(pred))
    st=obs[:3]
