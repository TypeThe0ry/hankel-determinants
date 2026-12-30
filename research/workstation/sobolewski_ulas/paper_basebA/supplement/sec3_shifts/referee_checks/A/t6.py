from common import *
from fractions import Fraction as Fr
for b in (3,4,5):
    c=b-1; done=0
    for j in range(0,6):
        for q in range(1,12):
            tau=b-1; mu=1; k=b*j+tau; n=b*q+1; m=j+1
            if XY('H','H',n,n+k,b) or not XY('D','D',q,q+j,b): continue
            Dp=D(m,q,b)
            sigp=Fr(S(m,q,b),Dp) if Dp else None
            x0=tau+Fr(tau*(tau-1),2*c)*sigp if tau>=2 else tau
            d,e,G_=D(j,q,b),D(j,q+1,b),G(j,q,b)
            h0,h1,T0,T1=h(m,q,b),h(m,q+1,b),T(m,q,b),T(m,q+1,b)
            g=gam(m,q,b)
            P=d*h1+c*e*h0+((x0+2*mu-b)*d-Fr(mu*mu,c)*S(j,q,b))*T1+c*((x0+2*mu-b)*e-Fr(mu*mu,c)*S(j,q+1,b))*T0-2*mu*G_*g
            Phi=d*T1+c*e*T0
            F=Dp**(tau-1)
            hk,Tk=h(k,n,b),T(k,n,b)
            r1=Fr(hk,F*P) if P else None; r2=Fr(Tk,F*Phi) if Phi else ('T0' if Tk==0 else 'Tbad')
            print(b,j,q,'D_q=',d,'h=',hk,'ratio h/(F P)=',r1,'T ratio',r2)
            done+=1
            if done>=3: break
        if done>=3: break
