import numpy as np
def U(n,x):
    a,b=0.0,1.0
    for _ in range(n): a,b=b,b-x*a
    return a
for b in list(range(5,16))+[20,30,60]:
    lo,hi=-3/(b*(b-1)),3/((b-1)*(b-2))
    xs=np.linspace(lo,hi,601)
    Q2=lambda x: sum((b-1-j)*U(j,x) for j in range(1,b-1))
    P1=lambda x: sum((i+1)*U(i,x) for i in range(1,b-1))+U(b-2,x)+x**(b-2)
    phi=[-U(b,x)/P1(x) for x in xs]; psi=[1/Q2(x) for x in xs]
    e0=min(1+x*U(b-1,x) for x in xs)
    ok= lo<=min(phi) and max(phi)<=hi and lo<=min(psi) and max(psi)<=hi and lo<=lo/b
    print(b,ok,'phi [%.3f,%.3f] psi [%.3f,%.3f] (units of J ends) e0min %.4f'%(min(phi)/(-lo),max(phi)/(-lo),min(psi)/hi,max(psi)/hi,e0))
