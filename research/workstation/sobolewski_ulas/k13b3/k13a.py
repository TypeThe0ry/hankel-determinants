exec(open('../note3/supplement/check_shift10_b3.py').read().split('UMAX=27')[0])
F['W2']=lambda i,j:w(i+j+3); F['H5']=lambda i,j:s(i+j+5); F['W4']=lambda i,j:w(i+j+5); F['H13']=lambda i,j:s(i+j+13)
def P5(q,x,mu=2):
    d,S=DS('W4',q); e,eS=DS('W4',q+1); G=bord('W4',q)
    hA,TA=DS('H5',q+1); hB,TB=DS('H5',q); gm=bord('H5',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
def ispow2(z):
    z=abs(z); 
    if z==0: return False
    num,den=int(z.p),int(z.q)
    return num&(num-1)==0 and den&(den-1)==0
bad=0
for n in range(1,90):
    q,rho=divmod(n,3); h=DS('H13',n)[0]
    d,S=DS('W4',q)
    if rho==0:
        h5,T5=DS('H5',q); pred=d*d*(h5+(2-Q(3,2)*Q(S,d) if d else 0)*T5) if d else None
    elif rho==1:
        pred=d*P5(q,1+Q(S,2*d))[0] if d else None
    else:
        e,eS=DS('W4',q+1)
        pred=e*P5(q,1+Q(eS,2*e))[0] if e else None  # guess
    ok = (pred is None) or (h==0 and pred==0) or (pred!=0 and ispow2(Q(h)/pred))
    if not ok: bad+=1; print('mismatch',n,h,pred)
print('bad',bad)
