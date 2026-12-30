exec(open('k10.py').read().split("bad=0")[0])
F['H2']=lambda i,j:s(i+j+2)
for u in range(1,30):
    q=3*u
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    d,S=DS('W3',q); e,eS=DS('W3',q+1); G=bord('W3',q)
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q); gm=bord('H4',q)
    hu,Tu=DS('H2',u); hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    if not (D1u and d): continue
    su=q_(S1u,D1u); gg=q_(G1,D1u)
    print(u,'sig3q',q_(S,d),'3s/(1+3s)',3*su/(1+3*su),'e/d',q_(e,d),'g^2/(1+3s)',gg**2/(1+3*su),'G/d',q_(G,d),'gg',gg,
      'TA/TB',q_(TA,TB) if TB else None,'Phih/(D1u Tu)',q_(D1u*Tv+2*D1v*Tu,D1u*Tu) if Tu else None,
      'lastH4', q_(gm,hA) if hA else None, 'g4/TA',q_(gm,TA) if TA else None,'gh/Tu',q_(gh,Tu) if Tu else None)
