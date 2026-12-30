from common import *
from fractions import Fraction as Fr
import sys
bad=0
# F0-F4
for b in range(3,9):
    c=b-1
    for l in range(1,4):
        L=b**(l-1)
        for x in range(0,b**4+5):
            G=inI(x,l,b,'G');Dd=inI(x,l,b,'D');Tt=inI(x,l,b,'T');Hh=inI(x,l,b,'H')
            dig=[(x//b**i)%b for i in range(6)]
            if G!=(1<=dig[l-1]<=b-2): bad+=1;print('digG',b,l,x)
            if Hh and not Dd or Dd and not G: bad+=1;print('F0',b,l,x)
            if G and any(dig[i] for i in range(l-1)) and not Dd: bad+=1;print('F1',b,l,x)
            if x>=1:
                if Dd and not inI(x-1,l,b,'G'): bad+=1;print('F2a')
                if Hh and not inI(x-1,l,b,'D'): bad+=1;print('F2b')
                if Tt!=inI(x-1,l,b,'G'): bad+=1;print('F2c')
            if G and not inI(x+1,l,b,'D') and not (x%b**l==c*L-1 or (b,l)==(3,1)): bad+=1;print('F3',b,l,x)
            if l>=2:
                xp,rho=divmod(x,b)
                if G!=inI(xp,l-1,b,'G'): bad+=1;print('F4G')
                if Dd!=inI(xp,l-1,b,'D' if rho==0 else 'G'): bad+=1;print('F4D',b,l,x)
                if Hh!=inI(xp,l-1,b,'D' if rho<=1 else 'G'): bad+=1;print('F4H',b,l,x)
print('F bad',bad)
# Lemma count
for b in range(3,12):
    c=b-1
    for tau in range(b):
        low=list(range(0,c-tau+1)); high=list(range(b-tau,b))
        def star(r): return c-tau-r if r<=c-tau else 2*b-1-tau-r
        for rho in range(b):
            q=5
            nr=lambda r:q+(r<rho)
            lowU=[r for r in low if r<star(r) and nr(r)!=nr(star(r))]
            highU=[r for r in high if r<star(r) and nr(r)!=nr(star(r))]
            f1=max(0,min(rho,c-tau-rho+1)); f2=max(0,min(rho+tau-b,b-rho))
            if (len(lowU),len(highU))!=(f1,f2): print('count',b,tau,rho)
            rr=(rho+tau)%b
            nU=len(lowU)+len(highU)
            if (nU==0)!=(rho==0 or rho+tau==b): print('a',b,tau,rho)
            if (nU>=2)!=(2<=rho<=b-2 and 2<=rr<=b-2): print('b',b,tau,rho)
            notrho=[r for r in lowU+highU if rho not in (r,star(r))]
            if bool(notrho)!=(1<=rho<=b-2 and 1<=rr<=b-2): print('c',b,tau,rho)
print('count done')
