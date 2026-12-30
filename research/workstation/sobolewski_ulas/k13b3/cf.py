import numpy as np
def f(t,t2,mu):
    if mu==2: n=t2**2*(1+t)**2 - t2*t**3 + t2*t**2 + 4*t2*t + 2*t2 - 3*t**3 + 4*t**2 + 10*t + 4
    else: n=t2**2*(1+t)**2 - t2*t**3 + 2*t2*t + t2 - 3*t**3 - 4*t**2 - 3*t - 1
    return n/(2*(1+t)*(t2*(1+t)+3*t+2))
T,T2=np.meshgrid(np.linspace(0,3,601),np.linspace(0,1,201))
for mu in [1,2]:
    v=f(T,T2,mu); i=np.unravel_index(v.argmin(),v.shape); print(mu,v.min(),T[i],T2[i])
