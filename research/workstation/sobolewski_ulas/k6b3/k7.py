exec(open('../k5b3w2/red5.py').read().split('N=130')[0])
H3=lambda i,j:s(i+j+3); H7=lambda i,j:s(i+j+7)
def cls(q): return ','.join(l for l,x in (('D',0),('D-1',1),('D+1',-1),('D-2',2),('D+2',-2)) if inD(q+x))
sg=lambda x:'+' if x>0 else ('-' if x<0 else '0')
mu=2
for q in range(1,60):
    C=cls(q)
    if not C: continue
    d,S=DS(W2,q); e,eS=DS(W2,q+1); G=bord(W2,q)
    hA,TA=DS(H3,q+1); hB,TB=DS(H3,q); gm=gam(H3,q)
    if not(d and e and TA and TB): print(q,C,'degenerate', 'd',d!=0,'e',e!=0,'TA',TA!=0,'TB',TB!=0); continue
    dl=fmpq(e,d); g=fmpq(G,d); r=fmpq(TA,c*dl*TB); De=g*g/dl; om=g*gm*TB
    b1=fmpq(hB,TB)-fmpq(hA,TA); b2=-fmpq(mu*mu,c)*De; b3=-fmpq(2*mu,c)*om/(dl*TB*TB)
    print(q,C,'brk',sg(b1),sg(b2),sg(b3),'r+1',sg(r+1),'%.4f'%(r+1),'eps',sg(dl),'th3A %.3f'%fmpq(hA,TA))
