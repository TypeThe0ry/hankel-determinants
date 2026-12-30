import os; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H6']=lambda i,j:s(i+j+6)
for p in range(0,27):
    D2,S2=DS('W2',p); D2v,S2v=DS('W2',p+1); G2=bord('W2',p)
    h0,T0_=DS('H2',p); h1,T1=DS('H2',p+1); g=bord('H2',p)
    h=[DS('H6',3*p+r)[0] for r in range(3)]; T=[DS('H6',3*p+r)[1] for r in range(3)]
    r0=Q(T[0],D2*D2*T0_) if D2*T0_ else ('z' if T[0]==0 else 'X')
    r1=Q(T[1],D2*D2*T1) if D2*T1 else ('z' if T[1]==0 else 'X')
    th=[]
    if T[0]: th.append(Q(h[0],T[0])-Q(h0,T0_)-Q(3,2)*Q(S2,D2))
    if T[1]: th.append(Q(h[1],T[1])-Q(h1,T1)-Q(3,2)*Q(S2,D2))
    c2=[D2*D2v*T1, G2*G2, D2*D2v*T0_, G2*g, D2*G2*T1]
    print(p,inD(p),r0,r1,th,'T2:',T[2],[Q(T[2],x) if x else None for x in c2], 'th2', Q(h[2],T[2]) if T[2] else None, 'G2',G2,'T1',T1)
