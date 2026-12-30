import os,sys,json; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
for t in range(0,40): F['W%d'%t]=(lambda tt:(lambda i,j:w(i+j+tt+1)))(t)
for m in range(1,41): F['H%d'%m]=(lambda mm:(lambda i,j:s(i+j+mm)))(m)
def win(n,a,b): return any(inD(e) for e in range(n+a,n+b+1))
M1,M2,QM=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
out=[]
for m in range(M1,M2+1):
    Wn='W%d'%(m-1); Hn='H%d'%m; j=m-1
    for q in range(0,QM):
        need2 = win(3*q+1,-2,3*j+1) or win(3*q+2,-2,3*j+1)
        need1 = win(3*q+1,-2,3*j+2)
        if not(need1 or need2): continue
        d,S=DS(Wn,q); e,eS=DS(Wn,q+1); G=bord(Wn,q); hA,TA=DS(Hn,q+1); hB,TB=DS(Hn,q); gm=bord(Hn,q)
        Phi=d*TA+c*e*TB
        rec=dict(m=m,q=q,n2=need2,n1=need1,d=d!=0,e=e!=0,TA=TA!=0,TB=TB!=0,G=G!=0,Phi=Phi!=0)
        for mu,x in ((2,1),(1,2)):
            P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
            rec['P%d'%mu]=(float(Q(P,Phi)) if Phi else ('zeroPhi', P!=0))
        if TA: rec['thA']=float(Q(hA,TA))
        if TB: rec['thB']=float(Q(hB,TB))
        if d and e and G and TB and TA and Phi:
            Dp=Q(eS,e)-Q(S,d); l=Q(G,e); rp=l*l*TA/(c*Dp*TB); Wp=l*gm/TB; bp=Q(hB,TB)-Q(hA,TA)
            rec.update(r1=float(rp+1),Dp=float(Dp),Wp=float(Wp),bp=float(bp),
                       br2=float((bp-2*Dp-2*Wp)/(rp+1)),br1=float((bp-Dp/2-Wp)/(rp+1)))
        out.append(rec)
    print('done m',m,file=sys.stderr,flush=True)
json.dump(out,open('/data/projects/math/sobolewski_ulas/uniform/survey_%d_%d.json'%(M1,M2),'w'))
