exec(open('k10.py').read().split("bad=0")[0])
F['H2']=lambda i,j:s(i+j+2)
for u in range(0,30):
    q=3*u+2
    D1u,S1u=DS('W1',u); D1v,S1v=DS('W1',u+1); G1=bord('W1',u)
    if not(D1u and D1v and G1): continue
    d,S=DS('W3',q); e,eS=DS('W3',q+1); G=bord('W3',q)
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q); gm=bord('H4',q)
    hv,Tv=DS('H2',u+1); gh=bord('H2',u)
    vv=q_(G1,D1v); s1v=q_(S1v,D1v); s1u=q_(S1u,D1u) ; a=s1v-s1u
    print(u,'e/d*vv^2',q_(e,d)*vv**2,'1+6s1v',1+6*s1v,'sig3q+1',q_(eS,e),'G/d / vv',q_(G,d)/vv if vv else None,
      'TB/TA',q_(TB,TA),'rho',q_(D1u,D1v),'gm/TA',q_(gm,TA),'pred',q_(gh,Tv)-vv if Tv else None, 'a',a)
