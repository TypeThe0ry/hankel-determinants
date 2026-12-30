import os; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H3']=lambda i,j:s(i+j+3); F['H6']=lambda i,j:s(i+j+6); F['H7']=lambda i,j:s(i+j+7)
F['W6']=lambda i,j:w(i+j+7); F['W7']=lambda i,j:w(i+j+8)
def Pt(u,x,mu=2):
    d,S=DS('W2',u); e,eS=DS('W2',u+1); G=bord('W2',u)
    hA,TA=DS('H3',u+1); hB,TB=DS('H3',u); gm=bord('H3',u)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
bad=0
for u in range(0,22):
    D2,S2=DS('W2',u); D2v,S2v=DS('W2',u+1); G2=bord('W2',u)
    h3,T3=DS('H3',u); h3v,T3v=DS('H3',u+1); g3=bord('H3',u)
    h=[DS('H7',3*u+r)[0] for r in range(4)]; T=[DS('H7',3*u+r)[1] for r in range(4)]
    g=[bord('H7',3*u+r) for r in range(3)]
    P0,Ph=Pt(u,0)
    out=[]
    out.append(('T0',up2(T[0],D2*D2*T3) if T[0] or D2*T3 else True))
    out.append(('T1',up2(T[1],D2*Ph) if T[1] or D2*Ph else True))
    out.append(('T2',up2(T[2],D2v*Ph) if T[2] or D2v*Ph else True))
    out.append(('rel1',D2*T3*T[1]==Ph*T[0]))
    out.append(('rel2',D2*T[2]==-c*D2v*T[1]))
    out.append(('rel3',c*D2v*T3v*T[2]==Ph*T[3]))
    if T[0] and D2: out.append(('th0',Q(h[0],T[0])==Q(h3,T3)+2-Q(3,2)*Q(S2,D2)))
    if T[1] and D2: out.append(('th1',Q(h[1],T[1])==Q(Pt(u,1+Q(S2,2*D2))[0],Ph)))
    if T[2] and D2v: out.append(('th2',Q(h[2],T[2])==Q(Pt(u,1+Q(S2v,2*D2v))[0],Ph)))
    if T[0] and D2 and T3: out.append(('g0',g[0]==T[0]*(Q(g3,T3)+c*Q(G2,D2))))
    if T[3] and D2v and T3v: out.append(('g2',g[2]==T[3]*(Q(g3,T3v)-Q(G2,D2v))))
    f=[k for k,v in out if not v]
    print(u, 'fail' if f else 'ok', f, 'g1/T1=',(Q(g[1],T[1]) if T[1] else None), 'g1=',g[1]==0)
