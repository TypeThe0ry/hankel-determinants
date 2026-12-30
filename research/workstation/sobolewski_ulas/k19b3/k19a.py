import os; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H3']=lambda i,j:s(i+j+3); F['H6']=lambda i,j:s(i+j+6); F['H7']=lambda i,j:s(i+j+7)
F['W6']=lambda i,j:w(i+j+7); F['W7']=lambda i,j:w(i+j+8); F['W3']=lambda i,j:w(i+j+4)
def P7(q,x,mu):
    d,S=DS('W6',q); e,eS=DS('W6',q+1); G=bord('W6',q)
    hA,TA=DS('H7',q+1); hB,TB=DS('H7',q); gm=bord('H7',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
bad=0
for u in range(0,20):
    D2,S2=DS('W2',u); G2=bord('W2',u); T1=DS('H7',3*u+1)[1]
    if D2 and bord('H7',3*u+1)!=-Q(G2,D2)*T1: bad+=1; print('g7_1',u)
for n in range(1,70):
    q,rho=divmod(n,3)
    d6,S6=DS('W6',q); d7,S7=DS('W7',q)
    h=int(fmpz_mat(n,n,[s(i+j+19) for i in range(n) for j in range(n)]).det())
    if rho==0:
        h7,T7=DS('H7',q); f=d6*d6*(h7+(2-Q(3,2)*Q(S6,d6))*T7) if d6 else None
    elif rho==1:
        f=d6*P7(q,1+Q(S6,2*d6),2)[0] if d6 else None
    else:
        e6,eS6=DS('W6',q+1); f=e6*P7(q,1+Q(eS6,2*e6),2)[0] if e6 else None
    if not(f is None or up2(h,f)): bad+=1; print('19',n,h,f)
    h=int(fmpz_mat(n,n,[s(i+j+20) for i in range(n) for j in range(n)]).det())
    if rho==0:
        h7,T7=DS('H7',q); f=d7*d6*(h7+(1+(Q(S7,d7)-Q(S6,d6))/2)*T7) if d6 and d7 else None
    elif rho==1:
        f=d7*P7(q,2+Q(S7,2*d7),1)[0] if d7 else None
    else:
        e6,eS6=DS('W6',q+1); h7,T7=DS('H7',q+1)
        f=d7*e6*(h7+(1+(Q(S7,d7)-Q(eS6,e6))/2)*T7) if d7 and e6 else None
    if not(f is None or up2(h,f)): bad+=1; print('20',n,h,f)
    h=int(fmpz_mat(n,n,[s(i+j+21) for i in range(n) for j in range(n)]).det())
    if rho<2:
        h7,T7=DS('H7',q+rho); f=d7*d7*h7+Q(3,2)*d7*S7*T7
    else:
        f=DS('H7',q+1)[1]*bord('W7',q)**2
    if not(f==0 and h==0 or f!=0 and up2(h,f)): bad+=1; print('21',n,h,f)
print('bad',bad)
