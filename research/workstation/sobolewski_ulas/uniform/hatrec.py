import sympy as sp
Th,s,t,tp,x,mu=sp.symbols('Theta s t tp x mu')
K=1+2*s+t; Kp=1+2*s+tp
st=dict(s0=1-1/K,s1=1-1/Kp,th0=Th+1+(t-s)/2,th1=Th+1+(tp-s)/2,X1=-K/(Kp-K),ss=sp.Integer(1))
def PP(st,Y):
    X1=st['X1'];X2=1-X1
    return sp.simplify(x+2*mu-3+X1*st['th1']+X2*st['th0']-mu**2/2*(X1*st['s0']+X2*st['s1'])-2*mu*Y)
Y=-sp.Rational(1,2)
for a in range(0,5):
    X1=st['X1'];X2=1-X1
    Y2=sp.simplify(X1*X2*(st['s1']-st['s0'])*(st['th0']-st['th1'])/2)
    print('a',a,'Y^2',Y2,' sigma*',st['ss'],' P/Phi =',sp.expand(PP(st,-sp.sqrt(Y2))))
    ss=st['ss']; L0=1+st['s0']+2*ss; L1=1+st['s1']+2*ss
    st=dict(s0=1-1/L0,s1=1-1/L1,th0=st['th0']+sp.Rational(3,2)*ss,th1=st['th1']+sp.Rational(3,2)*ss,
            X1=sp.simplify(X1*L0/(X1*L0+X2*L1)),ss=3*ss/(1+3*ss))
