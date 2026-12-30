import os; os.chdir('../note3/supplement'); exec(open('check_shift1315_b3.py').read().split('UM=27')[0])
F['H6']=lambda i,j:s(i+j+6); F['W6']=lambda i,j:w(i+j+7)
def P6(q,x,mu):
    d,S=DS('W5',q); e,eS=DS('W5',q+1); G=bord('W5',q)
    hA,TA=DS('H6',q+1); hB,TB=DS('H6',q); gm=bord('H6',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
bad=0
for n in range(1,75):
    q,rho=divmod(n,3)
    d5,S5=DS('W5',q); d6,S6=DS('W6',q)
    h=int(fmpz_mat(n,n,[s(i+j+16) for i in range(n) for j in range(n)]).det())
    if rho==0:
        h6,T6=DS('H6',q); f=d5*d5*(h6+(2-Q(3,2)*Q(S5,d5))*T6) if d5 else None
    elif rho==1:
        f=d5*P6(q,1+Q(S5,2*d5),2)[0] if d5 else None
    else:
        e5,eS5=DS('W5',q+1); f=e5*P6(q,1+Q(eS5,2*e5),2)[0] if e5 else None
    if not(f is None or up2(h,f)): bad+=1; print('16',n,h,f)
    h=int(fmpz_mat(n,n,[s(i+j+17) for i in range(n) for j in range(n)]).det())
    if rho==0:
        h6,T6=DS('H6',q); f=d6*d5*(h6+(1+(Q(S6,d6)-Q(S5,d5))/2)*T6) if d5 and d6 else None
    elif rho==1:
        f=d6*P6(q,2+Q(S6,2*d6),1)[0] if d6 else None
    else:
        e5,eS5=DS('W5',q+1); h6,T6=DS('H6',q+1)
        f=d6*e5*(h6+(1+(Q(S6,d6)-Q(eS5,e5))/2)*T6) if d6 and e5 else None
    if not(f is None or up2(h,f)): bad+=1; print('17',n,h,f)
print('bad',bad)
