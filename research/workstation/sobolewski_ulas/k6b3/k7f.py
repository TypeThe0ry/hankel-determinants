exec(open('k7d.py').read().split('for q in')[0])
H1=lambda i,j:s(i+j+1); W=lambda i,j:1+nu(i+j+1)
import sympy as sp
expr_src=open('sym7.py').read()
# numeric formula from sym7 output
def formula(thu,dl,r,De,om,su,s1u,x):
    num=(sp.Rational(3,2)*De**2*dl**2*s1u + De**2*dl**2*thu + De**2*dl**2*x - De**2*dl**2 + 3*De*dl**2*r*s1u**2 + sp.Rational(3,2)*De*dl**2*r*s1u*su + 2*De*dl**2*r*s1u*thu + 2*De*dl**2*r*s1u*x - De*dl**2*r*s1u/2 + De*dl**2*r*su*thu + De*dl**2*r*su*x - De*dl**2*r*su + De*dl**2*r*thu + De*dl**2*r*x + De*dl**2*r + 3*De*dl**2*s1u**2 + sp.Rational(3,2)*De*dl**2*s1u*su + 2*De*dl**2*s1u*thu + 2*De*dl**2*s1u*x - De*dl**2*s1u/2 + De*dl**2*su*thu + De*dl**2*su*x - De*dl**2*su + De*dl**2*thu + De*dl**2*x + De*dl**2 - 2*De*dl*om - om**2*s1u - om**2*su/2 - om**2/2)
    den=(De*dl**2*(De + 2*r*s1u + r*su + r + 2*s1u + su + 1))
    return num/den
Q=lambda z: sp.Rational(int(z.p),int(z.q))
for u in range(1,30):
    if not inD(u): continue
    q=3*u
    D0,S0=DS(W,u); D1_,S1_=DS(W,u+1); G=bord(W,u)
    h0,T0=DS(H1,u); h1,T1=DS(H1,u+1); gm=gam(H1,u)
    d1u,s1=DS(W1,u)
    dl=fmpq(D1_,D0); r=fmpq(T1,c*dl*T0); g=fmpq(G,D0); De=fmpq(S1_,D1_)-fmpq(S0,D0); om=g*gm/T0
    thu=fmpq(h0,T0); su=fmpq(S0,D0); s1u=fmpq(s1,d1u)
    for x in (fmpq(1),fmpq(3,2)):
        P,Phi=P2(q,x)
        act=Q(P/Phi)
        f=formula(Q(thu),Q(dl),Q(r),Q(De),Q(om),Q(su),Q(s1u),Q(x))
        print(u,x,act,sp.nsimplify(f),act==f)
