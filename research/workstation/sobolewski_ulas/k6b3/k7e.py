exec(open('k7d.py').read().split('for q in')[0])
for q in range(0,90):
    if not (need1(q) or need2(q)): continue
    d,S=DS(W2,q); e,eS=DS(W2,q+1); G=bord(W2,q)
    hA,TA=DS(H3,q+1); hB,TB=DS(H3,q); gm=gam(H3,q)
    if d and e and TA and TB: continue
    vals=dict(d=d,S=S,e=e,eS=eS,G=G,hA=hA,TA=TA,hB=hB,TB=TB,gm=gm)
    print(q,q%3,cls(q),' '.join('%s%s'%(k,sg(v)) for k,v in vals.items()), 'n1' if need1(q) else '', 'n2' if need2(q) else '')
