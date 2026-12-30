import sympy as sp
Th,A,B,x,mu=sp.symbols('Theta A B x mu')
def run(kind,amax=4):
    out=[]
    if kind=='B1':   # T_q=0 ; Kpp=1+B+2A
        K=1+B+2*A; v=sp.Symbol('v')
        st=dict(rho=-2*K/v**2, g=-1/v, w=v/2, s0=sp.Integer(1), s1=1-1/K, th=Th+sp.Rational(3,2)*A, ss=sp.Integer(1))
        def P(st): return sp.simplify(x+2*mu-3+st['th']-mu**2/2*st['s1']+st['rho']*st['w']**2-2*mu*st['g']*st['w']+mu**2*st['g']**2/st['rho'])
    else:            # T_{q+1}=0; K'=1+B+2A ; d=eK'/vr^2, G=e/vr, gamma=-vr T_q
        K=1+B+2*A; v=sp.Symbol('v')
        st=dict(rho=K/(2*v**2), g=1/v, w=-v, s0=1-1/K, s1=sp.Integer(1), th=Th+sp.Rational(3,2)*A, ss=sp.Integer(1))
        # P/Phi = th_q + x+2mu-3 - mu^2/2 s_q + [ -rho w^2 - mu g w ]  (rho=d/(2e), g=G/e, w=gamma/T_q)
        def P(st): return sp.simplify(st['th']+x+2*mu-3-mu**2/2*st['s1']-st['rho']*st['w']**2-mu*st['g']*st['w'])
    for a in range(amax):
        out.append(sp.expand(P(st)))
        ss=st['ss']; L0=1+st['s0']+2*ss; L1=1+st['s1']+2*ss
        if kind=='B1': st=dict(rho=st['rho']*L1/L0, g=st['g']/L0, w=st['w'], s0=1-1/L0, s1=1-1/L1, th=st['th']+sp.Rational(3,2)*ss, ss=3*ss/(1+3*ss))
        else: st=dict(rho=st['rho']*L0/L1, g=st['g']/L1, w=st['w'], s0=1-1/L0, s1=1-1/L1, th=st['th']+sp.Rational(3,2)*ss, ss=3*ss/(1+3*ss))
    return out
for kind in ('B1','B1p'):
    for a,e in enumerate(run(kind)): print(kind,a,e)
