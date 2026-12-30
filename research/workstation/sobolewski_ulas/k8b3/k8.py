exec(open('../note3/supplement/check_shift67_b3.py').read().split('print("=== Lemma tri')[0])
F['W3']=lambda i,j:w(i+j+4)
from flint import nmod_mat
def Pt(q,x):
    d,S=DS('W2',q); e,eS=DS('W2',q+1); G=bord('W2',q)
    hA,TA=DS('H3',q+1); hB,TB=DS('H3',q); gm=bord('H3',q)
    P=d*hA+c*e*hB+((x-1)*d-q_(S,2))*TA+c*((x-1)*e-q_(eS,2))*TB-2*G*gm
    return P, d*TA+c*e*TB
# W3 formulas
for n in range(0,120):
    q,r=divmod(n,3); d,S=DS('W3',n)
    if r==0: D1,S1=DS('W1',q); f=D1**3+3*D1*D1*S1; f1=3*D1*D1*S1
    elif r==1: f=f1=bord('W1',q)**2*DS('W1',q)[0]
    else: f=f1=bord('W1',q)**2*DS('W1',q+1)[0]
    assert (d,S)==(f,f1) or (d,S)==(-f,-f1),n
    assert (d!=0)==any(inD(e) for e in range(n-1,n+4)),n
print('W3 ok')
for n in range(1,100):
    A=fmpz_mat(n,n,[s(i+j+8) for i in range(n) for j in range(n)]); h=int(A.det())
    q,r=divmod(n,3)
    if r==0:
        D3,S3=DS('W3',q); D2,S2=DS('W2',q); hh,TT=DS('H3',q); f=c*D3*D2*hh+TT*(c*D3*D2+S3*D2-S2*D3)
    elif r==2:
        D3,S3=DS('W3',q); D2,S2=DS('W2',q+1); hh,TT=DS('H3',q+1); f=c*D3*D2*hh+TT*(c*D3*D2+S3*D2-S2*D3)
    else:
        D3,S3=DS('W3',q); P,Phi=Pt(q,2); f=c*D3*P+S3*Phi
    assert (h==0)==(f==0),n
    if h: assert up2(h,f),(n,h,f)
print('red8 ok')
need=lambda q: any(inD(q+x) for x in (-1,0,1,2,3))
for q in range(0,150):
    if not need(q): continue
    u,rr=divmod(q,3)
    for x in (fmpq(2),fmpq(5,2)):
        P,Phi=Pt(q,x)
        if rr==1: assert Phi and q_(P,Phi)==th('H1',u+1)+x-1+(sig('W1',u)-sig('W',u+1))/2,q
        elif rr==2: assert Phi and q_(P,Phi)==th('H1',u+1)+x-1+(sig('W1',u+1)-sig('W',u+1))/2,q
        elif inD(u) and u>=1:
            D0,S0=DS('W',u); D1_,S1_=DS('W',u+1); G=bord('W',u)
            h0,Tu=DS('H1',u); h1,Tu1=DS('H1',u+1); gm=bord('H1',u)
            dl=q_(D1_,D0); r=q_(Tu1,c*D1_*Tu)*D0; g=q_(G,D0); De=sig('W',u+1)-sig('W',u); ww=g*gm/Tu
            L=1+sig('W',u)+2*sig('W1',u)
            Fv=(r+1)/2-ww/dl-ww*ww*L/(2*De*dl*dl); E=De+(r+1)*L
            assert Fv/E>0 and Phi and q_(P,Phi)==th('H3',q)+x-fmpq(3,2)+Fv/E,q
        elif u==0: pass
        elif inD(u-1) and inD(u+1): assert Phi==0 and P==DS('W2',q)[0]*DS('H3',q+1)[1]*(th('H3',q+1)-th('H3',q))!=0
        elif inD(u-1): assert P==DS('W2',q)[0]*DS('H3',q+1)[0]!=0
        else: assert P==c*DS('W2',q+1)[0]*DS('H3',q)[0]!=0
print('closed forms ok')
pr=2**61-1
for n in range(1,400):
    d=nmod_mat(n,n,[s(i+j+8) for i in range(n) for j in range(n)],pr).det()
    assert (int(d)!=0)==any(inD(e) for e in range(n-2,n+9)),n
print('k=8 theorem n<400 ok')
