exec(open('../note3/supplement/check_shift89_b3.py').read().split("# W3 formulas")[0])
import sys
for t in range(0,12): F['W%d'%t]=(lambda tt: (lambda i,j: w(i+j+tt+1)))(t)
for m in range(1,13): F['H%d'%m]=(lambda mm: (lambda i,j: s(i+j+mm)))(m)
QMAX=int(sys.argv[1]) if len(sys.argv)>1 else 45
for m in range(1,11):
    Wn='W%d'%(m-1); Hn='H%d'%m
    bad=[]; thneg=0; cnt=0; r1=0
    for q in range(1,QMAX):
        h,T=DS(Hn,q)
        if T and q_(h,T)<=0: thneg+=1
        d,S=DS(Wn,q); e,eS=DS(Wn,q+1); G=bord(Wn,q)
        hA,TA=DS(Hn,q+1); gm=bord(Hn,q)
        if not(d and T and e): continue
        Phi=d*TA+c*e*T
        if Phi==0: r1+=1; continue
        for mu in (1,2):
            P0=d*hA+c*e*h+((2*mu-3)*d-q_(mu*mu*S,c))*TA+c*((2*mu-3)*e-q_(mu*mu*eS,c))*T-2*mu*G*gm
            lam=2*mu-3-q_(mu*mu,2)*q_(S,d)
            val=q_(P0,Phi)-lam-(q_(hA,TA) if TA else 0)
            cnt+=1
            if TA and val<=0: bad.append((q,mu,float(val)))
    print('m',m,'theta<=0:',thneg,'Phi=0 cases:',r1,'checked',cnt,'bracket<=0:',bad[:6],len(bad))
