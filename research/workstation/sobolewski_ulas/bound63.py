# Q6.3 optimal bound test: with F_L(z)=sum_{i=1}^L (2z)^(1-i)(z-1)/(z^i-1),
# sufficient condition for no root at z: for all L,L'>=1: |F_L| * (|2z|^L' - 1) * |2z|^L > |2z|^L' * |F_L'|
import numpy as np
x0=(3+5**.5)/4
LM=40
def F(z,LM):
    out=[]; s=0
    for i in range(1,LM+1):
        s=s+(2*z)**(1-i)*(z-1)/(z**i-1); out.append(s)
    return np.array(out)   # shape (LM, npts)
worst=(9,)
for x in list(np.linspace(x0,x0+0.02,21))+list(np.linspace(x0+0.02,2.0,60)):
    th=np.linspace(0,2*np.pi,20001)[:-1]
    z=x*np.exp(1j*th)
    A=np.abs(F(z,LM))            # |F_L|
    L=np.arange(1,LM+1)[:,None]
    lower=A*(2*x)**L             # |F_L| |2z|^L
    upper=A*(2*x)**L/((2*x)**L-1)  # |F_L'| |2z|^L'/(|2z|^L'-1)
    lo=lower.min(axis=0); up=upper.max(axis=0)
    ratio=(lo/up)
    i=ratio.argmin()
    if ratio[i]<worst[0]: worst=(ratio[i],x,th[i],lower[:,i].argmin()+1,upper[:,i].argmax()+1)
    if x<x0+0.0211 and abs(x-x0)<1e-9 or ratio[i]<1.0000001: print('x=%.5f min ratio %.6f at theta=%.4f L=%d Lp=%d'%(x,ratio[i],th[i],lower[:,i].argmin()+1,upper[:,i].argmax()+1))
print('worst',worst)
