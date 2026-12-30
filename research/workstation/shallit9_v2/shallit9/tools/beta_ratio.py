import sys, math
sys.path.insert(0,'tools')
from seq import prefix
N=int(sys.argv[1]); K=int(sys.argv[2])
a=prefix(K+2*N+6)
rows=[[1]*len(a),a[:]]
for n in range(1,N):
    prev,cur=rows[-2],rows[-1]
    rows.append([(cur[k]*cur[k+2]-cur[k+1]**2)//prev[k+2] for k in range(len(cur)-2)])
from fractions import Fraction
print("n  min log10|b|  at k   max log10|b|  (b=H_{n+1}(k)H_{n-1}(k)/H_n(k)^2)")
for n in range(1,N-1):
    lo=(9e9,0);hi=(-9e9,0)
    for k in range(K+1):
        num=rows[n+1][k]*rows[n-1][k]; den=rows[n][k]**2
        v=math.log10(abs(Fraction(num,den)))
        if v<lo[0]: lo=(v,k)
        if v>hi[0]: hi=(v,k)
    if n%8==0 or n<6: print(n,"%.3f %d  %.3f %d"%(lo[0],lo[1],hi[0],hi[1]),flush=True)
