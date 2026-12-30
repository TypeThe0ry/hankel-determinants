exec(open('lvl2.py').read().split('for u in')[0])
def P1u(u):
    d,s=DS(W0,u); e,es=DS(W0,u+1); g=bord(W0,u)
    hA,TA=DS(H1,u+1); hB,TB=DS(H1,u); gm=gam(H1,u)
    t=0
    P=d*hA+2*e*hB+((t-1)*d-fmpq(s,2))*TA+2*((t-1)*e-fmpq(es,2))*TB-2*g*gm
    Phi=d*TA+2*e*TB
    return P/Phi
for u in (2,6,8,18,20,24,26):
    R=P1u(u)
    for q in (3*u,3*u+1):
        v,t=Pphi(q)
        print(u,q,'diff',v-R, float(v-R),'t',t,'sig_u',sg(W0,u),'sig_u1',sg(W0,u+1),'s1u',sg(W1,u),'s1u1',sg(W1,u+1),'s2u',sg(W2,u))
