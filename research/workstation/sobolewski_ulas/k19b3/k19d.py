import os,sys; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H3']=lambda i,j:s(i+j+3); F['H7']=lambda i,j:s(i+j+7); F['W6']=lambda i,j:w(i+j+7); F['W3']=lambda i,j:w(i+j+4)
F['H1']=lambda i,j:s(i+j+1); F['W']=lambda i,j:w(i+j+1)
def P7(q,x,mu):
    d,S=DS('W6',q); e,eS=DS('W6',q+1); G=bord('W6',q)
    hA,TA=DS('H7',q+1); hB,TB=DS('H7',q); gm=bord('H7',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
def th7(m):
    h,T=DS('H7',m); return Q(h,T)
f={1:lambda K:-(4*K*K+K-2)/(2*K*(2*K-1)), 2:lambda K:(K*K-8*K+4)/(4*K*(2*K-1))}
g={1:lambda K:-(2*K**3-5*K*K+13*K-6)/(2*K*(2*K-1)), 2:lambda K:-(4*K**3-19*K*K+32*K-12)/(4*K*(2*K-1))}
bad=0; QM=int(sys.argv[1])
for u in range(0,QM):
    p,pp=divmod(u,3)
    D2,S2=DS('W2',u); D2v,S2v=DS('W2',u+1); G2=bord('W2',u)
    # rho'=1
    q=3*u+1
    for mu in (1,2):
        P,Ph=P7(q,Q(7,3),mu)
        T71=DS('H7',3*u+1)[1]; d62=DS('W6',3*u+2)[0]
        Dt=(Q(S2v,D2v)-Q(S2,D2)) if D2 and D2v else None
        if Ph!=0: bad+=1; print('Phi!=0 rho1',u)
        if Dt is not None and P!=-c*d62*T71*Dt/2: bad+=1; print('rho1 P',u,P,-c*d62*T71*Dt/2)
        if Dt is None and P!=0: print('rho1 note nonzero with D2=0',u)
    inDD=inD(p) or inD(p+1)
    if pp==1 and inDD and u>=1:
        Kp=1+Q(*DS('W',p+1)[::-1])+2*Q(*DS('W1',p)[::-1])
        for mu in (1,2):
            P,Ph=P7(3*u,0,mu)
            if Q(P,Ph)!=th7(3*u+1)+f[mu](Kp): bad+=1; print('B',u,mu)
    if pp==2 and inDD:
        Kpp=1+Q(*DS('W',p+1)[::-1])+2*Q(*DS('W1',p+1)[::-1])
        for mu in (1,2):
            P,Ph=P7(3*u+2,0,mu)
            if Q(P,Ph)!=th7(3*u+3)+g[mu](Kpp): bad+=1; print('C',u,mu)
print('bad',bad)
