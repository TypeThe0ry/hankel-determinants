from flint import fmpz_mat
from fractions import Fraction as Fr
b,a=4,1
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
def dt(q):
    M=fmpz_mat(q,q,[c(i+j+1)-c(i+j) for i in range(q) for j in range(q)]); D=int(M.det())
    return D,int((M+fmpz_mat(q,q,[1]*(q*q))).det())-D
sg=lambda v:'+' if v>0 else ('-' if v<0 else '0')
rows=[]
for q in range(1,121):
    d,t=dt(q); rows.append((q,d,t))
for name,f in (('delta',lambda d,t:d),('tau',lambda d,t:t),('delta-2tau',lambda d,t:d-2*t),('delta+4tau',lambda d,t:d+4*t),('x=delta/tau',lambda d,t:d*t),('x-2',lambda d,t:(d-2*t)*t),('x+4',lambda d,t:(d+4*t)*t)):
    print('%-12s'%name,''.join(sg(f(d,t)) for q,d,t in rows))
print('x values q=1..40:',[str(Fr(d,t)) if t else 'inf' for q,d,t in rows[:40]])
