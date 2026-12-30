exec(open('lvl2.py').read().split('for u in')[0])
for q in range(1,82):
    d1,_=DS(W1,q); e1,_=DS(W1,q+1)
    if not(d1 and e1): continue
    hA,TA=DS(H2,q+1); hB,TB=DS(H2,q)
    if not (TA and TB): continue
    v,t=Pphi(q); u,r=divmod(q,3)
    out=[q,r,'P/Phi',v]
    if r==2:
        h1,T1=DS(H1,u+1); pred=fmpq(h1,T1)+1+fmpq(3,2)*(1-sg(W0,u+1))
        out+=['pred_ok',v==pred]
    else:
        th=[ (fmpq(*DS(H1,x)) if DS(H1,x)[1] else None) for x in (u,u+1)]
        th=[ (fmpq(DS(H1,x)[0],DS(H1,x)[1]) if DS(H1,x)[1] else None) for x in (u,u+1)]
        out+=['th1_u',th[0],'th1_u1',th[1],'sig_u',sg(W0,u) if u else 0,'sig_u1',sg(W0,u+1),'s1u',sg(W1,u) if u else 0,'s1u1',sg(W1,u+1),'t',t]
    print(*[ (float(x) if isinstance(x,type(fmpq(1))) else x) for x in out])
