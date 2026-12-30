exec(open('red5.py').read().split('N=130')[0])
def cls(q):
    return ','.join(l for l,x in (('D',0),('D-1',1),('D+1',-1),('D-2',2)) if inD(q+x))
for q in range(1,82):
    C=cls(q)
    if not C: continue
    d1,s1=DS(W1,q); e1,es1=DS(W1,q+1); g1=bord(W1,q)
    if not (d1 and e1): print(q,C,'degenerate'); continue
    hA,TA=DS(H2,q+1); hB,TB=DS(H2,q); gm=gam(H2,q); d2,s2=DS(W2,q)
    t=2+fmpq(s2,d2)/2
    P=d1*hA+2*e1*hB+((t-1)*d1-fmpq(s1,2))*TA+2*((t-1)*e1-fmpq(es1,2))*TB-2*g1*gm
    Phi=d1*TA+2*e1*TB
    dl=fmpq(e1,d1); g=fmpq(g1,d1); r=fmpq(TA,2*dl*TB); lam=t-1-fmpq(s1,d1)/2
    thA=fmpq(hA,TA); thB=fmpq(hB,TB); Dl=g*g/dl; om=g*gm*TB
    b1=thB-thA; b2=-Dl/2; b3=-om/(dl*TB*TB)
    val=lam+thA+(b1+b2+b3)/(r+1)
    assert val==P/Phi
    sg=lambda x:'+' if x>0 else ('-' if x<0 else '0')
    print(q,C,'P/Phi %.4f lam+thA %.3f | brk %s%s%s r+1 %s (%.4f) eps %s | sum/(r+1) %.4f'%(val,lam+thA,sg(b1),sg(b2),sg(b3),sg(r+1),r+1,sg(dl),(b1+b2+b3)/(r+1)))
