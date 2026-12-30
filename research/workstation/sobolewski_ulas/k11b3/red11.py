exec(open('../k10b3/check_shift10_b3.py').read().split('UMAX=27')[0])
F['W4']=lambda i,j:w(i+j+5); F['W2']=lambda i,j:w(i+j+3)
def P4mu(q,x,mu):
    d,S=DS('W3',q); e,eS=DS('W3',q+1); G=bord('W3',q)
    hA,TA=DS('H4',q+1); hB,TB=DS('H4',q); gm=bord('H4',q)
    P=d*hA+c*e*hB+((x+2*mu-3)*d-Q(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-Q(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
def up2(a,b_):
    if a==0 or b_==0: return a==b_
    z=abs(Q(a,1)/b_); p_,q2=int(z.p),int(z.q)
    while p_%2==0: p_//=2
    while q2%2==0: q2//=2
    return p_==1 and q2==1
bad=0
for n in range(1,90):
    A=fmpz_mat(n,n,[s(i+j+11) for i in range(n) for j in range(n)]); hh=int(A.det())
    q,r=divmod(n,3)
    if r==0:
        d4,S4=DS('W4',q); d3,S3=DS('W3',q); h4,T4=DS('H4',q)
        if not(d4 and d3): continue
        f=d4*d3*(h4+(1+Q(1,2)*(Q(S4,d4)-Q(S3,d3)))*T4)
    elif r==2:
        d4,S4=DS('W4',q); d3,S3=DS('W3',q+1); h4,T4=DS('H4',q+1)
        if not(d4 and d3): continue
        f=d4*d3*(h4+(1+Q(1,2)*(Q(S4,d4)-Q(S3,d3)))*T4)
    else:
        d4,S4=DS('W4',q)
        if not d4: continue
        P,Ph=P4mu(q,2+Q(S4,2*d4),1); f=d4*P
    if not up2(hh,f): bad+=1; print('mismatch',n,hh,f)
print('red11 bad',bad)
# W4 nonvanishing window
for n in range(0,120):
    d=DS('W4',n)[0]
    print(n,d!=0,[e for e in range(n-1,n+6) if inD(e)]) if (d!=0)!=any(inD(e) for e in range(n-1,n+5)) else None
