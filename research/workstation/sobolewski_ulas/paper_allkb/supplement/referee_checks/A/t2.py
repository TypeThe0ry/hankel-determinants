from common import *
from fractions import Fraction as Fr
import sys
b=int(sys.argv[1]); NT=int(sys.argv[2]); NN=int(sys.argv[3])
c=b-1
Dt={};St={};Gt={}
for t in range(NT+NN+3):
    for n in range(NN+2):
        Dt[t,n]=D(t,n,b);St[t,n]=S(t,n,b)
    for n in range(NN+1):
        Gt[t,n]=G(t,n,b)
bad=0
for t in range(NT):
    for n in range(1,NN):
        d,s,g=Dt[t,n],St[t,n],Gt[t,n]
        if (d==0)!=XY('D','D',n,n+t,b): bad+=1;print('Dzero',t,n)
        if (g==0)!=XY('G','G',n,n+t,b): bad+=1;print('Gzero',t,n)
        if d==0 and s!=0: bad+=1;print('DS',t,n)
        if g!=0 and (Dt[t,n]==0 or Dt[t,n+1]==0): bad+=1;print('GD')
        if g*g!=Dt[t,n]*St[t,n+1]-Dt[t,n+1]*St[t,n]: bad+=1;print('jac')
        if d!=0:
            sg=Fr(s,d)
            one=(n%b!=0 and (n+t)%b!=0)
            if one and sg!=1: bad+=1;print('sig1',t,n,sg)
            if not one and not(0<=sg<=Fr(b,b+1)): bad+=1;print('sigb',t,n,sg)
        # Wall/Gall magnitude formulas
        s_,tau=divmod(t,b); q,rho=divmod(n,b)
        nr=lambda r:q+(r<rho)
        def star(r): return c-tau-r if r<=c-tau else 2*b-1-tau-r
        lev=lambda r: s_ if r<=c-tau else s_+1
        blocks=[];seen=set()
        for r in range(b):
            if r in seen: continue
            rs=star(r); seen|={r,rs}; blocks.append((r,rs))
        unequal=[(r,rs) for (r,rs) in blocks if nr(r)!=nr(rs)]
        if len(unequal)==0:
            # D = +-(prod) * kappa as polynomial: det N + 1^T adj N 1
            detN=1; terms=[]
            for (r,rs) in blocks:
                p=nr(r); dd=Dt[lev(r),p]; ss=St[lev(r),p]
                if r==rs: terms.append((dd,ss))
                else: terms.append(((-1)**p*dd*dd, 2*(-1)**p*dd*ss))
            prod=1
            for x,_ in terms: prod*=x
            adj=0
            for i,(x,y) in enumerate(terms):
                pr=y
                for k2,(x2,_) in enumerate(terms):
                    if k2!=i: pr*=x2
                adj+=pr
            if abs(prod+adj)!=abs(d) or abs(adj)!=abs(s): bad+=1;print('Walla',t,n)
        elif len(unequal)==1:
            r0,rs0=unequal[0]
            val=Gt[lev(r0),q]**2
            for (r,rs) in blocks:
                if (r,rs)==(r0,rs0): continue
                val*=Dt[lev(r),nr(r)]**(1 if r==rs else 2)
            if abs(val)!=abs(d) or d!=s: bad+=1;print('Wallb',t,n,d,s,val)
        else:
            if d!=0 or s!=0: bad+=1;print('Wallc')
        # Gall
        nrho=[u for u in unequal if rho not in u]
        if nrho:
            if g!=0: bad+=1;print('Galla',t,n)
        else:
            val=Gt[lev(rho),q]
            for (r,rs) in blocks:
                if rho in (r,rs):
                    if r!=rs: val*=Dt[lev(rho),nr(star(rho))]
                    continue
                val*=Dt[lev(r),nr(r)]**(1 if r==rs else 2)
            if abs(val)!=abs(g): bad+=1;print('Gallb',t,n,g,val)
# borderall with signs
for k in range(NT):
    for n in range(1,NN):
        if T(k,n,b)!=c**(n-1)*Gt[k,n-1]: bad+=1;print('T',k,n)
        if gam(k,n,b)!=c**(n-1)*(c*Dt[k,n]-b*St[k,n]): bad+=1;print('gam',k,n)
        if (T(k,n,b)==0)!=XY('T','T',n,n+k,b): bad+=1;print('Tzero')
for m in range(1,NT):
    for q in range(0,NN):
        Phi=Dt[m-1,q]*T(m,q+1,b)+c*Dt[m-1,q+1]*T(m,q,b)
        if Phi!=c**q*Gt[m-1,q]*Dt[m,q]: bad+=1;print('Phi',m,q)
print('b',b,'bad',bad)
