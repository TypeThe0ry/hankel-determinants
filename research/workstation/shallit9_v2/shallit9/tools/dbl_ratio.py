import sys, math
sys.path.insert(0,'tools')
from seq import prefix
N=int(sys.argv[1]); K=int(sys.argv[2])
M=2*N+2; KK=2*K+4
a=prefix(KK+2*M+6)
rows=[[1]*len(a),a[:]]
for n in range(1,M):
    prev,cur=rows[-2],rows[-1]
    rows.append([(cur[k]*cur[k+2]-cur[k+1]**2)//prev[k+2] for k in range(len(cur)-2)])
import statistics as st
for n in (4,8,12,16,24,32):
  if 2*n>=len(rows): break
  for b in (0,1):
    r=[math.log10(abs(rows[2*n][2*k+b]))-2*math.log10(abs(rows[n][k])) for k in range(K)]
    r1=[math.log10(abs(rows[2*n][2*k+b]))-math.log10(abs(rows[n][k])) for k in range(K)]
    print("n=%d b=%d  log|H_2n(2k+b)|-2log|H_n(k)|: mean %.2f sd %.2f   -1x: mean %.2f sd %.2f"%(n,b,st.mean(r),st.pstdev(r),st.mean(r1),st.pstdev(r1)))
print("--- product fits")
L=lambda n,k: math.log10(abs(rows[n][k]))
for n in (8,16,24,32):
  for b in (0,1):
    best=[]
    for da in range(-1,3):
      for db in range(da,3):
        r=[L(2*n,2*k+b)-L(n,k+da)-L(n,k+db) for k in range(2,K)]
        best.append((st.pstdev(r),da,db,st.mean(r)))
    best.sort(); print(n,b,[(round(s,2),da,db) for s,da,db,m in best[:3]])
