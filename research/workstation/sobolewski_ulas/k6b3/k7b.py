exec(open('../k5b3w2/red5.py').read().split('N=130')[0])
H3=lambda i,j:s(i+j+3); H7=lambda i,j:s(i+j+7); W0=lambda i,j:1+nu(i+j+1)
def P2(q,x):
    d,S=DS(W2,q); e,eS=DS(W2,q+1); G=bord(W2,q)
    hA,TA=DS(H3,q+1); hB,TB=DS(H3,q); gm=gam(H3,q)
    mu=2
    P=d*hA+c*e*hB+((x+2*mu-3)*d-fmpq(mu*mu*S,c))*TA+c*((x+2*mu-3)*e-fmpq(mu*mu*eS,c))*TB-2*mu*G*gm
    return P, d*TA+c*e*TB
sgf=lambda f,n:(lambda d,S: fmpq(S,d) if d else None)(*DS(f,n))
# verify residue formulas for H7 quickly
for n in range(1,90):
    q,r=divmod(n,3); h=mat(H7,n).det()
    if r==0:
        d,S=DS(W2,q); hh,TT=DS(H3,q); f=d*(d*hh*4+TT*(d*(8)-6*S))   # 4 D^2 (h+ (2-1.5 sigma)T)
    elif r==1:
        d,S=DS(W2,q); P,Phi=P2(q,1); f=d*P+fmpq(S,2)*Phi
    else:
        d,S=DS(W2,q+1); P,Phi=P2(q,1); f=d*P+fmpq(S,2)*Phi
    assert (h==0)==(f==0),(n,h,f)
    if h:
        rr=fmpq(h,1)/f; num=abs(int(rr.p)); den=int(rr.q)
        while num%2==0: num//=2
        while den%2==0: den//=2
        if (num,den)!=(1,1): print("bad",n,r,rr)
print('k=7 residue formulas ok (n<90)')
