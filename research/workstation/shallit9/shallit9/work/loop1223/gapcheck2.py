# independent re-implementation of the per-n rank bound (formulas re-read from R321_REVIEW (a)(b)(c))
from fractions import Fraction
BASE=131072
T=[(16,4),(32,6),(64,9),(128,14),(256,21),(512,30),(1024,43),(2048,62)]
def cdiv(x,y): return (x+y-1)//y
def rankbound(n):
    out=0
    for b,e in T:
        L=(e+1)*(e+2)//2; r=e*(e+1)//2
        s=1
        while s<=n:
            if s>=e:
                A=(L-1)*(e-1)+2*e*(s-1)        # adjugate-entry degree bound
                G=L*(e-1)+2*e*(s-1)            # common multiplier degree
                U=cdiv(A,s); H=1+cdiv(G,s); Hp=H-(e-1)
                B=b*s; Q=n//B
                q=min(Q-Hp-U-1, Q-e)           # row and column degree budgets
                if q>0 and q+Hp<=BASE:         # parent order verified
                    out=max(out,r*s*q)
            s*=2
    return out
w=Fraction(0); wn=0
for n in range(BASE+1,1<<19):
    k=Fraction(2*n,rankbound(n))-1
    if k>w: w,wn=k,n
print('sup on [2^17,2^19):',w,float(w),'at',wn)
