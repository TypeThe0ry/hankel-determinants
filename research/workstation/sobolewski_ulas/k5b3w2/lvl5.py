exec(open('lvl2.py').read().split('for u in')[0])
def Pmu(u,mu,t=0):
    d,s=DS(W0,u); e,es=DS(W0,u+1); g=bord(W0,u)
    hA,TA=DS(H1,u+1); hB,TB=DS(H1,u); gm=gam(H1,u)
    P=d*hA+2*e*hB+((t+2*mu-3)*d-fmpq(mu*mu*s,2))*TA+2*((t+2*mu-3)*e-fmpq(mu*mu*es,2))*TB-2*mu*g*gm
    Phi=d*TA+2*e*TB
    return P/Phi
for u in (2,6,8,18,20,24,26):
    for q in (3*u,3*u+1):
        v,t=Pphi(q)
        print(u,q,' '.join('mu%d %.5f'%(mu,float(v-Pmu(u,mu))) for mu in (1,2,3,4)),'sig_u %.4f s1u %.4f sig_u1 %.4f'%(sg(W0,u),sg(W1,u),sg(W0,u+1)))
