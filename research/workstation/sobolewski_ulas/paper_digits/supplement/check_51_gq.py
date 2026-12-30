# Exact delta_q, tau_q for (b,a)=(5,1), q<180: lists q with g_q=0 and the first x_q.
import flint
b,a=5,1
def c(m):
    t=0
    while m: t+=(m%b==a); m//=b
    return t
dt={0:(1,0)}
for q in range(1,180):
    D=[[c(i+j+1)-c(i+j) for j in range(q)] for i in range(q)]
    dl=flint.fmpz_mat(D).det(); B=[r+[1] for r in D]+[[1]*q+[0]]; t=-flint.fmpz_mat(B).det()
    dt[q]=(int(dl),int(t))
from fractions import Fraction as F
zs=[q for q in range(0,179) if dt[q+1][0]*dt[q][1]-dt[q][0]*dt[q+1][1]==0]
print('g_q=0 at',zs)
print('x:',[(q,str(F(*dt[q]) if dt[q][1] else 'inf')) for q in list(range(1,30))+[113,114,116,117,133,134,136,137]])
