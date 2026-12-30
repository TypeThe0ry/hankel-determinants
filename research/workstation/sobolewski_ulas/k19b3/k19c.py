import os,sys; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H3']=lambda i,j:s(i+j+3); F['H7']=lambda i,j:s(i+j+7); F['W6']=lambda i,j:w(i+j+7)
def win(n,a,b): return any(inD(m) for m in range(n+a,n+b+1))
QM=int(sys.argv[1]); res={}
for q in range(0,QM):
    u,rp=divmod(q,3); pp=u%3
    if rp==1: continue
    if not (win(3*q+1,-2,20) or win(3*q+2,-2,19)): continue
    d,S=DS('W6',q); e,eS=DS('W6',q+1); G=bord('W6',q)
    hA,TA=DS('H7',q+1); hB,TB=DS('H7',q); gm=bord('H7',q)
    Phi=d*TA+c*e*TB
    if not(d and TB and TA and G and Phi): res.setdefault((rp,pp),[]).append((q,'degenerate',d!=0,TB!=0,TA!=0,G!=0,Phi!=0)); continue
    Dp=Q(eS,e)-Q(S,d); l=Q(G,e); rpr=l*l*TA/(c*Dp*TB); Wp=l*gm/TB; bp=Q(hB,TB)-Q(hA,TA)
    for mu in (1,2):
        br=(bp-Q(mu*mu,2)*Dp-mu*Wp)/(rpr+1)
        V=-3+2*mu-Q(mu*mu,2)*Q(S,d)+Q(hA,TA)+br
        res.setdefault((rp,pp),[]).append((q,mu,float(V),float(Q(hA,TA)),float(br),'sgn r+1,b,D,W',[int((z>0)-(z<0)) for z in (rpr+1,bp,Dp,Wp)]))
for k in sorted(res):
    print(k)
    for z in res[k]: print('   ',z)
