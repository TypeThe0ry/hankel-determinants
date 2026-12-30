exec(open('k10.py').read().split("bad=0")[0])
def inDl(x): return inD(x)
for q in range(1,90):
    u,rr=divmod(q,3)
    d,S=DS('W3',q); e,eS=DS('W3',q+1); G=bord('W3',q)
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q); gm=bord('H4',q)
    if not(d and TB): continue
    delta=q_(e,d); g=q_(G,d); Dl=q_(eS,e)-q_(S,d) if e else None
    r=q_(TA,c*delta*TB) if e else None
    beta=(q_(hB,TB)-q_(hA,TA)) if TA else None
    ww=g*q_(gm,TB)
    print(q,rr,'u',u,inD(u),inD(u+1),inD(u-1),'th4q=%.3f'%float(q_(hB,TB)),'r=',r,'beta=',beta,'Dl3=',Dl,'w=%.3f'%float(ww), 'sig3=',q_(S,d))
