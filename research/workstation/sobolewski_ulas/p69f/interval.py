import numpy as np
def U(n,x):
    a,b=0.0,1.0
    for _ in range(n): a,b=b,b-x*a
    return a
def F(b,x):
    # 1 - V_b + x^b, V_n = U_{n+1} - x U_{n-1}
    return 1-(U(b+1,x)-x*U(b-1,x))+x**b
for b in [9,10,11,12,15,20,40,80,200]:
    c=3.0; xs=np.linspace(-c/b**2,c/b**2,4001); xs=xs[xs!=0]
    phi=[x*x*U(b,x)/(b*x*U(b,x)-F(b,x)) for x in xs]
    psi=[x*x/(b*x+U(b+2,x)-1) for x in xs]
    S=[(1-U(b+1,x))/x for x in xs]; inc0=[(1+x*U(b-1,x))*x/F(b,x) for x in xs]
    print(b,'phi*b^2 in [%.3f,%.3f]'%(min(phi)*b*b,max(phi)*b*b),'psi*b^2 [%.3f,%.3f]'%(min(psi)*b*b,max(psi)*b*b),'S>0',min(S)>0,'inc0 sign',min(inc0)>0, 'Fx/x min %.3g'%min(F(b,x)/x for x in xs))
