from sympy import *
x,mu,thp,s1,dl,Dl,rr,w,L=symbols('x mu theta_p s1 delta Delta r w L')
c=2
def gen(sq,thq1,bp,Dp,rp,Wp): return x+2*mu-3-mu**2/2*sq+thq1+(bp-mu**2/c*Dp-2*mu/c*Wp)/(rp+1)
def tilde_exprs(t,tp,th,b,r,W):
    D=tp-t; M=1+3*t; Mp=1+3*tp
    Pi=1-2*t+th-b+(b-2*D-2*W)/(r+1)
    e0=gen(1-1/M, Pi+1+t/2, (b*r+2*D+2*W)/(r+1), 1/M, M*(r+1)/D, W/D+c)
    e2=gen(1, th-b+2-Rational(3,2)*tp, Pi-1+2*tp-th+b, -1/Mp, -D*r/(Mp*(r+1)), (W-c*D*r)/(Mp*(r+1)))
    return Pi,e0,e2
# class A
t=1-1/L; tp=1-1/(L+Dl); th=thp+Rational(3,2)*s1
b=w**2/(c*dl**2*Dl*rr); r=rr*L/(L+Dl); W=w/(dl*(L+Dl))
Pi,e0,e2=tilde_exprs(t,tp,th,b,r,W)
for name,e in (('Pi',Pi),('e0',e0),('e2',e2)):
    f=factor(together(e-x-th)); n,d=fraction(f)
    print(name,'  value - x - theta3_u = '); print('  num:',factor(n)); print('  den:',factor(d))
