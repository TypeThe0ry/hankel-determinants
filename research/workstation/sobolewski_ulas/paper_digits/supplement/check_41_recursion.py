"""Base 4, digit 1: evaluates theta_n = det H_n / S_n for n <= N through the proven recursions
(identities.py 4 1), checking at every step that the quantities divided by are nonzero
(tau_q != 0, x_q != x_{q+1}, det Z != 0).  Then det H_n != 0 iff theta_n != 0.  Usage: python check_41_recursion.py N"""
import sys
from fractions import Fraction as Fr
N=int(sys.argv[1]); Q=N//4+2
g=lambda x:(x*x+1)/(x*x+4*x-2)
X={1:Fr(1),2:Fr(-1,3)}
X[3]=g(X[1])
for q in range(4,Q+1):
    m,r=divmod(q,4)
    if r==0: assert X[m]!=2; X[q]=X[m]/4
    elif r==1: assert X[m]**2+4*X[m]-2!=0; X[q]=g(X[m])
    elif r==2: X[q]=Fr(-1,3)
    else: assert X[m+1]**2+4*X[m+1]-2!=0; X[q]=g(X[m+1])
# tau_{4q}=4t^4 x(x-2)(x^2+2x+2)/x ... checks of nonvanishing (see identities.py 4 1 output)
for q in range(1,Q):
    assert X[q]!=X[q+1], q
th={1:Fr(0),2:Fr(1,2),3:Fr(1,3)}
for n in range(4,N+1):
    q,r=divmod(n,4); n0=-(-n//4)
    if r<2: x=X[q]; assert (x-2)*(x*x+2*x+2)!=0; inc=-(2*x+1)/((x-2)*(x*x+2*x+2))
    elif r==2: x=X[q]; assert 2*x+1!=0; inc=x/(2*x+1)
    else: y=X[q+1]; assert 2*y+1!=0; inc=y/(2*y+1)
    th[n]=th[n0]+inc
Z=[n for n in th if th[n]==0]
print('N=%d: theta_n=0 exactly for n in'%N,Z,'; min |theta_n| (n>=2) = %.3g'%min(abs(float(th[n])) for n in th if n>=2))
