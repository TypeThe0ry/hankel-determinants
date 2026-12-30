exec(open('k7b.py').read().split('# verify')[0])
H1=lambda i,j:s(i+j+1)
need1=lambda q: any(inD(q+x) for x in (-1,0,1,2))
need2=lambda q: any(inD(q+x) for x in (0,1,2,3))
for q in range(0,60):
    for rho,needf in ((1,need1),(2,need2)):
        if not needf(q): continue
        t=1+(sgf(W2,q) if rho==1 else sgf(W2,q+1))/2
        P,Phi=P2(q,t)
        u,rr=divmod(q,3)
        info=''
        if Phi!=0:
            v=P/Phi
            th=[fmpq(*DS(H1,x)) if False else (fmpq(DS(H1,x)[0],DS(H1,x)[1]) if DS(H1,x)[1] else None) for x in (u,u+1,u+2)]
            info='P/Phi %.4f th1(u,u+1,u+2) %s'%(float(v),[None if z is None else round(float(z),4) for z in th])
        else:
            info='Phi=0, P %s'%('nz' if P else 'ZERO')
        print('q',q,'q mod3',rr,'rho',rho,info)
