exec(open('k7b.py').read().split('# verify')[0])
def cls(q): return ','.join(l for l,x in (('D',0),('D-1',1),('D+1',-1),('D-2',2),('D+2',-2),('D-3',3)) if inD(q+x))
need1=lambda q: any(inD(q+x) for x in (-1,0,1,2))
need2=lambda q: any(inD(q+x) for x in (0,1,2,3))
sg=lambda x:'+' if x>0 else ('-' if x<0 else '0')
for q in range(0,90):
    if not (need1(q) or need2(q)): continue
    d,S=DS(W2,q); e,eS=DS(W2,q+1); G=bord(W2,q)
    hA,TA=DS(H3,q+1); hB,TB=DS(H3,q); gm=gam(H3,q)
    out='q %d (u=%d,%d) cls[%s] D2q %s D2q1 %s T3q %s T3q1 %s'%(q,q//3,q%3,cls(q),sg(d),sg(e),sg(TB),sg(TA))
    if d and e and TA and TB:
        dl=fmpq(e,d); r=fmpq(TA,c*dl*TB); g=fmpq(G,d); om=g*gm*TB
        thA=fmpq(hA,TA); thB=fmpq(hB,TB); beta=thB-thA; Dl=fmpq(eS,e)-fmpq(S,d)
        br=beta-2*Dl-2*om/(dl*TB*TB)
        out+=' delta%s r+1=%.3f beta%s Delta%s om%s bracket%s'%(sg(dl),float(r+1),sg(beta),sg(Dl),sg(om),sg(br))
        out+=' OK' if br*(r+1)>0 else ' NEEDS'
    print(out)
