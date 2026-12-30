exec(open('k7g.py').read().split('for q in')[0])
bad=0
for q in range(1,200):
    if not (need1(q) or need2(q)): continue
    u,rr=divmod(q,3)
    for x in (fmpq(1),fmpq(7,5)):
        P,Phi=P2(q,x)
        if rr==1:
            pred=fr(H1,u+1)+x+(1+sgm(W1,u)-sgm(W,u+1))/2
        elif rr==2:
            pred=fr(H1,u+1)+x+(1+sgm(W1,u+1)-sgm(W,u+1))/2
        else:
            if not inD(u): continue
            D0,S0=DS(W,u); D1_,S1_=DS(W,u+1); G=bord(W,u)
            h0,T0=DS(H1,u); h1,T1=DS(H1,u+1); gm=gam(H1,u)
            dl=fmpq(D1_,D0); r=fmpq(T1,c*dl*T0); g=fmpq(G,D0); De=fmpq(S1_,D1_)-fmpq(S0,D0); w=g*gm/T0
            su=fmpq(S0,D0); s1=sgm(W1,u); L=1+su+2*s1
            F=2*(r+1)-2*w/dl-w*w*L/(2*De*dl*dl); E=De+(r+1)*L
            pred=fr(H1,u)+fmpq(3,2)*s1+(x-1)+F/E
        ok=(Phi!=0 and P/Phi==pred)
        if not ok: bad+=1; print('FAIL',q,x,P,Phi)
print('done, bad =',bad)
