exec(open('red5.py').read().split('N=130')[0])
def cls(q):
    return ''.join(l for l,x in (('D',0),('D-1',1),('D+1',-1),('D-2',2)) if inD(q+x))
for q in range(0,45):
    C=cls(q)
    if not C: continue
    d1,s1=DS(W1,q); e1,es1=DS(W1,q+1); g1=bord(W1,q)
    hA,TA=DS(H2,q+1); hB,TB=DS(H2,q); gm=gam(H2,q)
    d2,s2=DS(W2,q)
    info=dict(D1q=d1!=0,D1q1=e1!=0,G1=g1!=0,T2q=TB!=0,T2q1=TA!=0,h2q=hB!=0,h2q1=hA!=0,gam=gm!=0,D2=d2!=0)
    extra=''
    if d1 and e1 and TB and TA:
        dl=fmpq(e1,d1); r=fmpq(TA,c*dl*TB); g=fmpq(g1,d1); om=g*gm*TB
        extra='delta %s r %.4f om_sign %d' % ('+' if dl>0 else '-', float(r), (om>0)-(om<0))
    print(q,C,' '.join(k for k,v in info.items() if not v) or 'allnz', extra)
