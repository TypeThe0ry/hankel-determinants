exec(open('k13a.py').read().split('bad=0')[0])
F['W5']=lambda i,j:w(i+j+6); F['H14']=lambda i,j:s(i+j+14); F['H15']=lambda i,j:s(i+j+15)
bad=0
for n in range(1,90):
    q,rho=divmod(n,3)
    # k=14
    h=DS('H14',n)[0]; d4,S4=DS('W4',q); d5,S5=DS('W5',q)
    if rho==0:
        h5,T5=DS('H5',q); pred = d5*d4*(h5+(1+(Q(S5,d5)-Q(S4,d4))/2)*T5) if d4 and d5 else None
    elif rho==1:
        pred = d5*P5(q,2+Q(S5,2*d5),mu=1)[0] if d5 else None
    else:
        e4,eS4=DS('W4',q+1); h5,T5=DS('H5',q+1)
        pred = d5*e4*(h5+(1+(Q(S5,d5)-Q(eS4,e4))/2)*T5) if d5 and e4 else None
    ok=(pred is None) or (h==0 and pred==0) or (pred!=0 and ispow2(Q(h)/pred))
    if not ok: bad+=1; print('k14 mismatch',n,rho,h,pred)
    # k=15 tri j=5
    h=DS('H15',n)[0]
    if rho<2:
        h5,T5=DS('H5',q+rho); pred = d5*d5*(h5+Q(3,2)*(Q(S5,d5) if d5 else 0)*T5) if d5 else DS('W5',q)[1]**2*T5*0
        if not d5: pred=None
    else:
        pred = DS('H5',q+1)[1]*bord('W5',q)**2
    ok=(pred is None) or (h==0 and pred==0) or (pred!=0 and ispow2(Q(h)/pred))
    if not ok: bad+=1; print('k15 mismatch',n,rho,h,pred)
print('bad',bad)
