exec(open('k13a.py').read().split('bad=0')[0])
def hat(u):
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    d=Q(D1v,D1u); g=Q(G1,D1u); r=Q(Tv,c*D1v)/Tu*D1u/D1u  # r = Tv/(c d Tu)
    r=Q(Tv,Tu)/(c*d)
    D=g*g/d; th0=Q(hu,Tu); th1=Q(hv,Tv); be=th0-th1; W=g*Q(gh,Tu)/d
    s=Q(S1u,D1u); sp=Q(S1v,D1v)
    D2u,S2u=DS('W2',u); D2v,S2v=DS('W2',u+1); G2=bord('W2',u)
    t2=Q(S2u,D2u); t2p=Q(S2v,D2v)
    return dict(d=d,g=g,r=r,D=D,th0=th0,th1=th1,be=be,W=W,s=s,sp=sp,t2=t2,t2p=t2p,D2=t2p-t2,L=1+2*s+t2,Lp=1+2*sp+t2,L1=1+2*sp+t2p)
def formula(u,rp,mu,x):
    H=hat(u); r,D,be,W,s,sp,t2,t2p=[H[k] for k in 'r D be W s sp t2 t2p'.split()]
    L,Lp,L1=H['L'],H['Lp'],H['L1']
    th5=[H['th0']+1+(t2-s)/2, 1+t2/2-s/2+H['th1']+(be-D/2-W)/(r+1), H['th1']+1+(t2-sp)/2, H['th1']+1+(t2p-sp)/2]
    if rp==0: s4=1-1/L; Dp=1/L; rr=L*(r+1)/D; Wp=W/D+1
    if rp==1: s4=Q(1); Dp=-1/Lp; rr=-D*r/(Lp*(r+1)); Wp=(W-D*r)/(Lp*(r+1))
    if rp==2: s4=1-1/Lp; Dp=H['D2']/(Lp*L1); rr=EPS*Lp/L1; Wp=-H['D2']/L1
    bp=th5[rp]-th5[rp+1]
    return x+2*mu-3-Q(mu*mu,2)*s4+th5[rp+1]+(bp-Q(mu*mu,c)*Dp-Q(2*mu,c)*Wp)/(rr+1)
import sys
for EPS in [1,-1]:
    bad=0;tot=0
    for u in [1,2,5,6,7,8,17,18,19,20]:
        for rp in range(3):
            q=3*u+rp
            for mu in [1,2]:
                x=Q(7,3)
                P,Ph=P5(q,x,mu)
                if Ph==0: continue
                try: f=formula(u,rp,mu,x)
                except ZeroDivisionError: continue
                tot+=1
                if f!=Q(P,Ph): bad+=1; 
                if f!=Q(P,Ph) and EPS==1: print('bad',u,rp,mu,float(f),float(Q(P,Ph)))
    print('EPS',EPS,'bad',bad,'of',tot)
