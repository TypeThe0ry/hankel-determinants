exec(open('../k5b3w2/red5.py').read().split('N=130')[0])
H6=lambda i,j:s(i+j+6)
def G2(q): return bord(W2,q)
print('G2 nonzero q:',[q for q in range(0,60) if G2(q)!=0])
for n in range(1,100):
    q,r=divmod(n,3); h=mat(H6,n).det()
    d2,s2=DS(W2,q)
    if r==0:
        hh,TT=DS(H2,q); f=d2*d2*(c*hh+3*s2*TT) if True else 0
        f=d2*(c*d2*hh+3*s2*TT)
    elif r==1:
        hh,TT=DS(H2,q+1); f=d2*(c*d2*hh+3*s2*TT)
    else:
        hh,TT=DS(H2,q+1); f=TT*G2(q)**2
    ok=(h==0)==(f==0)
    rat=None
    if h and f:
        rr=fmpq(h,1)/f; num=abs(int(rr.p)); den=int(rr.q)
        while num%2==0: num//=2
        while den%2==0: den//=2
        rat=(num,den)
    print(n,r,'H6',h!=0,'f',f!=0,'ok',ok,'ratio2-free',rat)
